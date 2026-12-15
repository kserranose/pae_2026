#!/bin/bash

DB="/home/enteropatogeno/db/bakta/db"
GENOMAS_DIR="/home/enteropatogeno/results/kevin/pae/genomas"
OUT="/home/enteropatogeno/results/kevin/pae/anotacion_bakta"
TMP_DIR="${OUT}/tmp_bakta"
THREADS=120

mkdir -p "$OUT" "$TMP_DIR"

for fasta in "$GENOMAS_DIR"/*.fasta; do
    [ -e "$fasta" ] || continue

    # Freno de seguridad: detiene la corrida si quedan menos de 5 GB libres en disco
    libre_kb=$(df -k "$OUT" | awk 'NR==2 {print $4}')
    if [ "$libre_kb" -lt 5242880 ]; then
        echo "ALERTA: Menos de 5 GB libres en disco. Deteniendo corrida."
        break
    fi

    id=$(basename "$fasta" .fasta)
    echo "=== [$(date '+%Y-%m-%d %H:%M:%S')] Anotando: $id ==="

    bakta --db "$DB" \
      --output "$OUT" \
      --prefix "$id" \
      --tmp-dir "$TMP_DIR" \
      --genus Pseudomonas \
      --species aeruginosa \
      --keep-contig-headers \
      --skip-plot \
      --threads "$THREADS" \
      --force \
      "$fasta"

    # Elimina temporales y comprime los archivos más pesados tras cada genoma
    rm -rf "${TMP_DIR:?}/"*
    gzip -f "${OUT}/${id}.gbff" "${OUT}/${id}.gff3" "${OUT}/${id}.json" 2>/dev/null
done

rmdir "$TMP_DIR" 2>/dev/null
echo "=== [$(date '+%Y-%m-%d %H:%M:%S')] Proceso finalizado en $OUT ==="
