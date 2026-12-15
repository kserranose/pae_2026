# pae_2026 — Resistoma de PAEs peruanos
primero se hizo el control de calidad genómico y flujo de trabajo en Bash/scripts sobre aislamientos clínicos de *Pseudomonas aeruginosa* del Perú.

## 1. Metadatos de partida (`metadata.xlsx`)
- **Total de registros:** 91 cepas clinicas, se identificaron mediante espectrometría de masas (maldi-tof), distribuidos en 2023 (61; 67.0%), 2024 (10; 11.0%), 2025 (3; 3.3%) y 2026 (17; 18.7%).
- **Departamentos principales:** Lima (60; 65.9%), La Libertad (7; 7.7%), Lambayeque (5; 5.5%) y Ayacucho (4; 4.4%), sobre 11 departamentos y 12 ciudades.
- **Tipos de muestra más frecuentes:** Orina (24), secreción bronquial (23), secreción de herida (9), secreción traqueal (7) y sangre (6).

## 2. Scripts ejecutados en Bash
- **`correr_quast.sh`:** Activa el entorno `py38`, verifica espacio libre en disco (`>= 5 GB`), detecta archivos `.fasta`/`.fa`/`.fna`, ejecuta `quast.py` (`-t 120 --no-icarus --no-html`), limpia archivos intermedios y genera `consenso_resumen_quast.tsv` evaluando `# contigs <= 500`.
- **`correr_checkm.sh`:** Ejecuta `checkm lineage_wf` en el entorno `checkm` (`-t 120 --tab_table`), agrupa archivos por genoma, limpia directorios temporales y exporta `alertas_calidad.tsv` para completitud `< 90%` o contaminación `> 5%`.

## 3. Control de calidad y filtrado (`n = 91` genomas evaluados)
- **Genomas conservados (64):** Pertenecen a `o__Pseudomonadales (UID4488)`, tienen `<= 200` contigs (52–198), completitud de 99.27%–99.68%, contaminación de 0.11%–1.73% y GC de 65.49%–66.54%.
- **Genomas eliminados (27):** Excluidos por superar los 200 contigs, por no pertenecer a *Pseudomonadales* o por contaminación elevada:
  - **7 genomas de 2026 (`f__Vibrionaceae (UID4865)`, GC ~45.3%)
  - **1 genoma con alerta crítica (`BC-0746-24`, `k__Bacteria (UID203)`):**
  - **19 genomas de `o__Pseudomonadales (UID4488)` con `> 200` contigs:** 

## 4. Anotación con Bakta y preparación de AMRFinderPlus (`n = 64` genomas)
- **`anotar_bakta.sh`:** Este programa anota los genomas`*.fasta` con Bakta (`--genus Pseudomonas --species aeruginosa --keep-contig-headers --skip-plot -t 120`), verifica `>= 5 GB` libres, limpia `tmp_bakta` y comprime `.gbff`, `.gff3` y `.json`.
- **`resumen_bakta_64_genomas.xlsx`:** Este bash hace un resumen de anotación de los 64 genomas conservados (longitud 6.28–7.40 Mb, mediana 6.90 Mb; GC 65.5%–66.5%, mediana 65.9%; densidad codificante 88.1%–89.9%, mediana 88.8%; 5,702–6,903 CDS, mediana 6,325.5; 131–350 hipotéticas, mediana 239.0; 57–65 tRNAs, 5–8 rRNAs, 44–56 ncRNAs y 0–4 arreglos CRISPR).
- **`correr_amrfinder_bakta.sh`:** Este bash descomprime salidas de Bakta (excepto `*.hypotheticals.*`),`.gff3` antes de `##FASTA`, ejecuta `amrfinder --annotation_format bakta --organism Pseudomonas_aeruginosa --plus -t 120` y genera `matriz_resistoma_amrfinder.tsv binaria de ausencia (0) y presencia (1)`.
