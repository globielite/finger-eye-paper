# Finger-eye transfer of the ocular surface microbiome

R code for the analyses in the paper. We compared the microbiome of the ocular
surface (OSM, both eyes) with that of the face and the fingertips of the same
participants (16S rRNA sequencing), and measured the ocular surface proteome in
one eye per participant.

## Setup

The analyses were run in R 4.6.2 with these packages:

- CRAN: ggplot2 4.0.4, ggrepel 0.9.8, patchwork 1.3.2, RColorBrewer 1.1-3, readxl 1.6.0, vegan 2.7-6, writexl 2.0.1
- Bioconductor: maaslin3 1.4.0
- GitHub: FEAST 0.1.0 (`cozygene/FEAST`, needs Rtools on Windows)

## Data

Participant data are not included in this repository. The scripts expect these
files in a folder called `data/`:

- `best_nb_tax_merged_freq_tax.tsv`: 16S ASV table (taxonomy and read counts per sample)
- `Finger_Eye_analysis_metadata.xlsx`: participant metadata, sheet "Analysis"
- `20260707_240_DZ (1).xlsx`: proteomics data (FragPipe output)

## Scripts

| Script | Analysis | Figures/tables |
|--------|----------|----------------|
| `01_demographic_data.R` | Demographics, eye rubbers vs. non-eye-rubbers | Table 1 |
| `02_microbiome_overview.R` | Read depth, species and phyla per site | Figure 1 |
| `03_species_overview.R` | Species shared between eye, face and hand | Figures 2, S2 |
| `04_negative_controls.R` | Negative controls (oxybuprocaine, water) | Figure 3 |
| `05_individuality.R` | Left-right similarity and alpha diversity | Figures 4, S3 |
| `06_hand_eye_transfer.R` | Matching eyes to the own hand and face, laterality | Figure S4 |
| `07_hand_eye_origin.R` | MaAsLin3, candidate species and shared ASVs | Figure 5 |
| `08_feast_analysis.R` | FEAST source tracking | Figure 6 |
| `09_proteomics.R` | Proteomics (run 08 first) | |

Run the scripts from the folder they are in. Results are saved in
`output/<script name>/`. Chloroplast and mitochondrial ASVs and samples with
fewer than 100 reads are excluded; the negative controls in script 04 are not
filtered by read count.

Script 08 takes about an hour. It saves finished FEAST runs in
`output/08_feast_analysis/feast_runs/`, so delete that folder if the data or
settings change.

## License

MIT
