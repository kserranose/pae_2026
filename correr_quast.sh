#!/bin/bash
set -euo pipefail

# --- 1. Parámetros y rutas ---
INPUT_DIR="${1:-/home/enteropatogeno/results/kevin/pae/genomas}"
OUT_DIR="${2:-$(dirname "$INPUT_DIR")/quast_resultados}"
THREADS="${3:-120}"
MIN_FREE_GB="${4:-5}"

# --- 2. Entorno y control de espacio ---
source /home/enteropatogeno/programas/anaconda_env/etc/profile.d/conda.sh
conda activate py38

mkdir -p "$OUT_DIR"
FREE_GB=$(df -BG "$OUT_DIR" | awk 'NR==2 {gsub("G","",$4); print $4}')
[ "$FREE_GB" -lt "$MIN_FREE_GB" ] && { echo "ERROR: Poco espacio (${FREE_GB} GB)"; exit 1; }

# --- 3. Detección de genomas ---
mapfile -t FASTA_FILES < <(find "$INPUT_DIR" -maxdepth 1 -type f \( -name "*.fasta" -o -name "*.fa" -o -name "*.fna" \) | sort)
[ "${#FASTA_FILES[@]}" -eq 0 ] && { echo "ERROR: Sin genomas en $INPUT_DIR"; exit 1; }

# --- 4. Ejecución de QUAST ---
rm -rf "$OUT_DIR"
quast.py "${FASTA_FILES[@]}" -o "$OUT_DIR" -t "$THREADS" --no-icarus --no-html

# --- 5. Limpieza de archivos innecesarios ---
rm -rf "$OUT_DIR"/{basic_stats,icarus_viewers,quast.log,report.{tex,pdf},transposed_report.{txt,tex}}

# --- 6. Consenso resumen y verificación de contigs ---
python3 - "$OUT_DIR" << 'PYEOF'
import os, sys, pandas as pd

df = pd.read_csv(os.path.join(sys.argv[1], "transposed_report.tsv"), sep="\t")
cols = [c for c in ["Assembly", "# contigs", "Total length", "Largest contig", "GC (%)", "N50", "N90", "L50", "# N's per 100 kbp"] if c in df.columns]
res = df[cols].copy()

if "# contigs" in res.columns:
    res["Criterio_contigs_<=500"] = res["# contigs"].apply(lambda x: "PASA" if x <= 500 else "REVISAR (>500)")

res.to_csv(os.path.join(sys.argv[1], "consenso_resumen_quast.tsv"), sep="\t", index=False)
gc_txt = f" | Mediana GC: {res['GC (%)'].median():.2f}%" if "GC (%)" in res.columns else ""
print(f"Evaluados: {len(res)} | <=500 contigs: {(res['# contigs'] <= 500).sum() if '# contigs' in res else 'N/A'}{gc_txt}")
PYEOF

# --- 7. Estado final ---
ls -lh "$OUT_DIR" && df -h "$OUT_DIR"
