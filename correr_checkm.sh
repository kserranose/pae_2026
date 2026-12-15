#!/usr/bin/env bash
set -euo pipefail

GENOMAS_DIR="${1:-/media/enteropatogeno/Data01/kevin_pae/genomas}"
OUT_DIR="${2:-/media/enteropatogeno/Data01/kevin_pae/checkm_resultados}"
EXT="${3:-fasta}"
THREADS="${4:-120}"

export TMPDIR="$OUT_DIR/tmp_sys"
mkdir -p "$OUT_DIR/por_genoma" "$OUT_DIR/tmp_work" "$TMPDIR"

# --- PASO 1: Correr CheckM lineage_wf ---
echo "=== PASO 1: CheckM lineage_wf ($THREADS hilos) ==="
conda run -n checkm checkm lineage_wf -t "$THREADS" -x "$EXT" --tab_table \
  -f "$OUT_DIR/resumen_checkm.tsv" "$GENOMAS_DIR" "$OUT_DIR/tmp_work"

# --- PASO 2: Agrupar archivos por genoma si existen ---
echo "=== PASO 2: Agrupar archivos por genoma ==="
shopt -s nullglob
for f in "$GENOMAS_DIR"/*."$EXT"; do
  b="$(basename "$f" ."$EXT")"
  hits=( "$OUT_DIR/tmp_work"/*"$b"* )
  [ "${#hits[@]}" -gt 0 ] && mkdir -p "$OUT_DIR/por_genoma/$b" && mv "${hits[@]}" "$OUT_DIR/por_genoma/$b/" 2>/dev/null || true
done
shopt -u nullglob
rmdir "$OUT_DIR/por_genoma" 2>/dev/null || true

# --- PASO 3: Borrar temporales ---
echo "=== PASO 3: Limpiar temporales ==="
rm -rf "$OUT_DIR/tmp_work" "$TMPDIR"

# --- PASO 4: Filtrar alertas (>5% contaminacion o <90% completitud) ---
echo "=== PASO 4: Alertas de calidad ==="
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="Completeness")c=i;if($i=="Contamination")k=i}print;next}(c>0&&$c<90)||(k>0&&$k>5)' \
  "$OUT_DIR/resumen_checkm.tsv" > "$OUT_DIR/alertas_calidad.tsv"

ls -lh "$OUT_DIR"
