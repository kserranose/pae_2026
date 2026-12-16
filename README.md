# Resistoma y filogenia de PAEs peruanos
**Objetivo:** Caracterizar el perfil de resistencia y la filogenia de los aislamientos clínicos peruanos de *Pseudomonas aeruginosa* (2023–2026).

Flujo y los resultados del resistoma de *Pseudomonas aeruginosa* de Perú.

## 1. De dónde partimos (`metadata.xlsx`)
- Son 91 cepas clínicas (MALDI-TOF), la mayoría de 2023 (61; 67.0%) y 2026 (17; 18.7%), y también de 2024 (10) y 2025 (3).
- Casi todo viene de Lima (60; 65.9%), además de La Libertad (7), Lambayeque (5), Ayacucho y otros departamentos.
- Las muestras más comunes son orina (24), secreción bronquial (23), herida (9), secreción traqueal (7) y sangre (6).

## 2. Control de calidad y filtro (de 91 a 64 genomas)
- Corrimos `correr_quast.sh` (entorno `py38`, checa >= 5 GB libres y resume `# contigs <= 500`) y `correr_checkm.sh` (`checkm lineage_wf` en entorno `checkm` y marca alertas si completitud < 90% o contaminación > 5%).
- Nos quedamos con **64 genomas** (`o__Pseudomonadales (UID4488)`, <= 200 contigs, completitud 99.27–99.68%, contaminación 0.11–1.73%, GC 65.49–66.54%).
- Sacamos **27 genomas**:
  - 7 de 2026 que resultaron `f__Vibrionaceae (UID4865)` (GC ~45.3%)
  - 1 con alerta crítica (`BC-0746-24`, `k__Bacteria (UID203)`): 1,073 contigs, 96.55% completitud y 15.14% contaminación.
  - 19 de `o__Pseudomonadales (UID4488)` con > 200 contigs

## 3. Bakta y AMRFinderPlus (64 genomas)
- `anotar_bakta.sh` anota los `*.fasta` con Bakta (`--genus Pseudomonas --species aeruginosa --keep-contig-headers --skip-plot -t 120`), revisa >= 5 GB libres, borra temporales y comprime `.gbff`, `.gff3` y `.json`.
- En `resumen_bakta_64_genomas.xlsx`: longitud de 6.28–7.40 Mb (mediana 6.90 Mb), GC 65.5–66.5% (mediana 65.9%), CDS 5,702–6,903 (mediana 6,325.5) y proteínas hipotéticas 131–350 (mediana 239.0).
- `correr_amrfinder_bakta.sh` descomprime salidas de Bakta (salvo `*.hypotheticals.*`), limpia `.gff3` antes de `##FASTA`, corre `amrfinder --annotation_format bakta --organism Pseudomonas_aeruginosa --plus -t 120` y arma `matriz_resistoma_amrfinder.tsv`.

## 4. Qué salió en la matriz de resistencia (64 genomas, 97 genes/mutaciones)
- Cada genoma trae entre 8 y 27 determinantes (mediana 18.0); los más cargados son `BC-2987-24` (27), `BC-0570-25` (26) y `BC-0575-25` (26).
- Casi fijos o muy frecuentes: `aph(3')-IIb`, `fosA` y `mexA` (64/64; 100%), `catB7` y `mexE` (63; 98.4%), `mexX` (62; 96.9%), `crpP` (54; 84.4%), `sul1` (49; 76.6%), `gyrA_T83I` (47; 73.4%), `pmrB_V15I` (45; 70.3%) y `parC_S87L` (44; 68.8%).
- En beta-lactamasas/carbapenemasas resaltan `blaPDC-3` (26; 40.6%), `blaOXA-395` (23; 35.9%), `blaOXA-2` y `blaOXA-846` (19; 29.7% cada uno), `blaVIM-2` (19; 29.7%), variantes de `blaIMP` (hasta 13 por variante) y `blaKPC-2` (2; 3.1%).

## 5. Parsnp e IQ-TREE
- Core con `parsnp 1.6.2`: `parsnp -r AE004091.fasta -d genomas -o parsnp_output`. Al repo solo subio `parsnp.tree` (4 kB) y `parsnp.snps.mblocks` (9 MB).
- Alineamiento con `harvesttools -i parsnp.ggr -M pae_align.fasta` y árbol en entorno `iqtree` con `iqtree2 -s pae_align.fasta -m MFP -B 1000 -nt AUTO` (`iqtree2 2.0.7`).

## 6. Visualización interactiva en Microreact
https://microreact.org/project/1hYu43Nn9LoYGomj6GdyTQ-resistoma-pae
