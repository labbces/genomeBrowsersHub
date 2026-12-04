export TRACKDB_TEMPLATE=/DataBig/genomeBrowsers/genomeBrowsersHub/trackDb.txt
export ANNOTATION_DIR=/DataBig/genomeBrowsers/SP803280_GSO2026/genomeHubAnnot/
export CRAM_REF_URL=https://labbces.cena.usp.br/genomeBrowsers/SP803280_GSO2026/cramRef/%s

eval "$(mamba shell hook --shell bash)"

mamba activate ucsc-hubcheck
bash /DataBig/genomeBrowsers/genomeBrowsersHub/prepare_ucsc_genome.sh SP80-3280_GSO2026.softmasked.fasta
