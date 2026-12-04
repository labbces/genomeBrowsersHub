module load minimap2/2.28 Samtools/1.22 bedtools/2.28.0

FASTA=SP80-3280_GSO2026.softmasked.fasta
PREFIX=SP80-3280_GSO2026.softmasked.HiFi

READS=../RAWDATA/PacBio/All_PacBioHiFi.fasta.gz

samtools faidx "$FASTA"

set -euo pipefail

minimap2 \
    -t 48 \
    -I 20G \
    -ax map-hifi \
    "$FASTA" \
    "$READS" |
    samtools sort \
        -@ 16 \
        -m 6G \
        --reference "$FASTA" \
        -O CRAM,version=3.0 \
        -o "${PREFIX}.cram" -

samtools quickcheck -v "${PREFIX}.cram"

samtools index -@ 16 "${PREFIX}.cram"

mkdir -p cramRef
##https://github.com/samtools/samtools/blob/develop/misc/seq_cache_populate.pl
perl seq_cache_populate.pl \
    -root "$PWD/cramRef" \
    -subdirs 0 \
    "$FASTA"


samtools view \
    -@ 16 \
    -u \
    -F 0x904 \
    -T "$FASTA" \
    "${PREFIX}.cram" |
    ./bedtools genomecov -ibam stdin -bg |
    LC_ALL=C sort -k1,1 -k2,2n \
    > "${PREFIX}.bedGraph"
