#!/usr/bin/env bash
set -euo pipefail

python3 - << 'PYEOF'
import csv, glob, os

bakta_dir = "/media/enteropatogeno/Data01/kevin_pae/anotacion_bakta"
out_tsv = "/media/enteropatogeno/Data01/kevin_pae/resumen_bakta_83_genomas.tsv"

field_map = {
    "Length": "Length_bp",
    "Count": "Contigs",
    "GC": "GC_pct",
    "N50": "N50_bp",
    "N90": "N90_bp",
    "N ratio": "N_ratio",
    "coding density": "Coding_density_pct",
    "tRNAs": "tRNAs",
    "tmRNAs": "tmRNAs",
    "rRNAs": "rRNAs",
    "ncRNAs": "ncRNAs",
    "ncRNA regions": "ncRNA_regions",
    "CRISPR arrays": "CRISPR_arrays",
    "CDSs": "CDSs",
    "pseudogenes": "pseudogenes",
    "hypotheticals": "hypotheticals",
    "sORFs": "sORFs",
    "gaps": "gaps",
    "oriCs": "oriCs",
    "oriVs": "oriVs",
    "oriTs": "oriTs",
}

ordered_cols = ["Genoma"] + list(field_map.values()) + ["CDSs_annotated_est"]
rows = []

for txt_path in sorted(glob.glob(os.path.join(bakta_dir, "*.txt"))):
    sample = os.path.basename(txt_path)[:-4]
    record = {"Genoma": sample}

    with open(txt_path, encoding="utf-8", errors="replace") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line or line.endswith(":") or ":" not in line:
                continue
            key, val = [x.strip() for x in line.split(":", 1)]
            if key in field_map:
                col = field_map[key]
                try:
                    num = float(val)
                    record[col] = int(num) if num.is_integer() else num
                except ValueError:
                    record[col] = val

    if isinstance(record.get("CDSs"), int) and isinstance(record.get("hypotheticals"), int):
        record["CDSs_annotated_est"] = max(record["CDSs"] - record["hypotheticals"], 0)

    rows.append(record)

with open(out_tsv, "w", encoding="utf-8", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=ordered_cols, delimiter="\t", restval="", extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)

print(f"Generado {out_tsv} con {len(rows)} genomas.")
PYEOF
