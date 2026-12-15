#!/usr/bin/env bash
set -uo pipefail

BASE_DIR="/media/enteropatogeno/Data01/kevin_pae"
BAKTA_DIR="${BASE_DIR}/anotacion_bakta"
OUT_DIR="${BASE_DIR}/amrfinder_bakta_res"
TMP_DIR="${BASE_DIR}/tmp_amrfinder_bakta"
UNZIP_DIR="${TMP_DIR}/bakta_unpacked"
MATRIZ_OUT="${OUT_DIR}/matriz_resistoma_amrfinder.tsv"
LOG_FILE="${OUT_DIR}/amrfinder_run.log"
AMRFINDER_BIN="/home/enteropatogeno/programas/anaconda_env/envs/amrfinder/bin/amrfinder"
THREADS=120

# --- PASO 1: Preparar carpetas y temporales en Data01 ---
mkdir -p "$OUT_DIR" "$TMP_DIR" "$UNZIP_DIR"
export TMPDIR="$TMP_DIR"
trap 'rm -rf "$TMP_DIR"' EXIT

# --- PASO 2: Descomprimir archivos .gz y sanear .gff3 de Bakta ---
while IFS= read -r -d '' gz; do
  out_gz="${UNZIP_DIR}/${gz#${BAKTA_DIR}/}"
  mkdir -p "$(dirname "$out_gz")"
  target="${out_gz%.gz}"
  gzip -dc "$gz" > "$target"

  # Si es un GFF3, cortar a partir de ##FASTA y conservar cabeceras ## y líneas válidas de 9 columnas
  if [[ "$target" == *.gff3 ]]; then
    clean_gff="${target}.clean"
    awk -F'\t' '
      /^##FASTA/ { exit }
      /^#/ { print; next }
      NF == 9 { print }
    ' "$target" > "$clean_gff"
    mv "$clean_gff" "$target"
  fi
done < <(find "$BAKTA_DIR" -maxdepth 2 -type f -name "*.gz" ! -name "*.hypotheticals.*" -print0 | sort -z)

# También sanear .gff3 que ya estuvieran descomprimidos en BAKTA_DIR
while IFS= read -r -d '' raw_gff; do
  rel="${raw_gff#${BAKTA_DIR}/}"
  target="${UNZIP_DIR}/${rel}"
  mkdir -p "$(dirname "$target")"
  awk -F'\t' '
    /^##FASTA/ { exit }
    /^#/ { print; next }
    NF == 9 { print }
  ' "$raw_gff" > "$target"
done < <(find "$BAKTA_DIR" -maxdepth 2 -type f -name "*.gff3" -print0 | sort -z)

pick_file() {
  local s="$1" ext="$2" p
  for p in "${UNZIP_DIR}/${s}.${ext}" "${UNZIP_DIR}/${s}/${s}.${ext}" "${BAKTA_DIR}/${s}.${ext}" "${BAKTA_DIR}/${s}/${s}.${ext}"; do
    [[ -f "$p" ]] && { printf '%s\n' "$p"; return 0; }
  done
  return 1
}

# --- PASO 3: Ejecutar AMRFinderPlus (-p + -n + -g + --annotation_format bakta) ---
mapfile -t FAA_LIST < <(
  { find "$UNZIP_DIR" "$BAKTA_DIR" -maxdepth 2 -type f -name "*.faa" ! -name "*.hypotheticals.faa"; } | sort -u
)
TOTAL="${#FAA_LIST[@]}"
[ "$TOTAL" -gt 0 ] || { echo "Sin archivos .faa" >&2; exit 1; }

idx=0
for faa_src in "${FAA_LIST[@]}"; do
  idx=$((idx + 1))
  sample="$(basename "$faa_src" .faa)"
  sample="${sample%.fna}"; sample="${sample%.fasta}"; sample="${sample%.fa}"
  out_tsv="${OUT_DIR}/${sample}.tsv"

  echo "[$idx/$TOTAL] Procesando: $sample" | tee -a "$LOG_FILE"
  [[ -s "$out_tsv" ]] && { echo "  -> Ya existe, saltando." | tee -a "$LOG_FILE"; continue; }

  faa="$(pick_file "$sample" "faa" || true)"
  fna="$(pick_file "$sample" "fna" || true)"
  gff="$(pick_file "$sample" "gff3" || true)"

  if [[ -n "$faa" && -n "$fna" && -n "$gff" ]]; then
    cmd=("$AMRFINDER_BIN" -p "$faa" -n "$fna" -g "$gff" --annotation_format bakta --organism Pseudomonas_aeruginosa --plus --threads "$THREADS" -o "$out_tsv")
  elif [[ -n "$faa" ]]; then
    cmd=("$AMRFINDER_BIN" -p "$faa" --organism Pseudomonas_aeruginosa --plus --threads "$THREADS" -o "$out_tsv")
  else
    echo "  -> FALLO: sin .faa para $sample" | tee -a "$LOG_FILE"; continue
  fi

  if "${cmd[@]}" >> "$LOG_FILE" 2>&1; then
    echo "  -> OK: $sample" | tee -a "$LOG_FILE"
  else
    echo "  -> FALLO en $sample (ver $LOG_FILE)" | tee -a "$LOG_FILE"
  fi
done

# --- PASO 4: Generar matriz consolidada ---
python3 - "$OUT_DIR" "$MATRIZ_OUT" << 'PYEOF'
import csv, glob, os, sys
from collections import defaultdict

out_dir, matriz_out = sys.argv[1], sys.argv[2]
hits, genes, genomes = defaultdict(dict), set(), []

for path in sorted(glob.glob(os.path.join(out_dir, "*.tsv"))):
    base = os.path.basename(path)
    if base == os.path.basename(matriz_out):
        continue
    g = base[:-4]
    genomes.append(g)
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("Element type") != "AMR":
                continue
            gene = (row.get("Gene symbol") or "").strip()
            if not gene:
                continue
            genes.add(gene)
            pid = float(row.get("% Identity to reference sequence") or 0.0)
            pcov = float(row.get("% Coverage of reference sequence") or 0.0)
            if gene not in hits[g] or (pid, pcov) > (hits[g][gene]["id"], hits[g][gene]["cov"]):
                hits[g][gene] = {"id": pid, "cov": pcov}

fmt = lambda v: f"{v:.2f}".rstrip("0").rstrip(".")
g_sorted = sorted(genes)

with open(matriz_out, "w", encoding="utf-8", newline="") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow(["Genoma"] + g_sorted)
    for g in genomes:
        w.writerow([g] + [
            f"1 (I{fmt(hits[g][gn]['id'])}%, C{fmt(hits[g][gn]['cov'])}%)" if gn in hits[g]
            else "0 (I10%, C5%)"
            for gn in g_sorted
        ])
PYEOF

# --- PASO 5: Limpiar temporales y dejar solo resultados ---
find "$OUT_DIR" -maxdepth 1 -type f ! -name "*.tsv" ! -name "$(basename "$LOG_FILE")" -delete
rm -rf "$TMP_DIR"
echo "Listo -> $OUT_DIR" | tee -a "$LOG_FILE"
