#!/usr/bin/env bash
# Prepare sequence and optional tracks for a UCSC assembly hub.
# Usage: bash prepare_ucsc_genome.sh [FASTA [PREFIX [GFF ...]]]
# TRACKDB_TEMPLATE: template trackDb.txt (default: same directory as script)
# TRACKDB_OUT: generated trackDb (default: OUTDIR/trackDb.generated.txt)
# groups.txt and track description HTML pages are generated beside TRACKDB_OUT.
# ANNOTATION_DIR: optional directory containing PREFIX.TOOL.gff or .gff3 files.
# CRAM_REF_URL: HTTP(S) MD5 reference URL ending in /%s for CRAM tracks.
set -euo pipefail
export LC_ALL=C

FASTA="${1:-B2.p_utg.GENOME.fasta}"
# Keep the .masked suffix when the input ends in .masked.
case "$FASTA" in
    *.masked) DEFAULT_PREFIX="$FASTA" ;;
    *)        DEFAULT_PREFIX="${FASTA%.*}" ;;
esac
PREFIX="${2:-$DEFAULT_PREFIX}"
BASE="${PREFIX%.masked}"
ENV="${ENV:-ucsc-hubcheck}"

TWOBIT="${PREFIX}.2bit"
CHROMSIZES="${PREFIX}.chrom.sizes"
AGP="${AGP:-${BASE}.agp}"
AGP_GENERATOR="${AGP_GENERATOR:-/DataBig/genomeBrowsers/bin/makeAgpFromFasta.py}"
RMSK="${RMSK:-${BASE}.RepeatMasker.out}"
# Prefer CRAMs matching the sequence prefix; retain the legacy unmasked
# prefix as a fallback for inputs whose name ends in .masked.
default_cram() {
    local type="$1"
    if [[ "$BASE" != "$PREFIX" && ! -f "${PREFIX}.${type}.cram" && -f "${BASE}.${type}.cram" ]]; then
        printf '%s\n' "${BASE}.${type}.cram"
    else
        printf '%s\n' "${PREFIX}.${type}.cram"
    fi
}
CRAMRNASeq="${CRAMRNASeq:-$(default_cram RNASeq)}"
CRAMHiFi="${CRAMHiFi:-$(default_cram HiFi)}"
OUTDIR=$(dirname -- "$PREFIX")
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
TRACKDB_TEMPLATE="${TRACKDB_TEMPLATE:-$SCRIPT_DIR/trackDb.txt}"
TRACKDB_OUT="${TRACKDB_OUT:-$OUTDIR/trackDb.generated.txt}"
CRAM_REF_URL="${CRAM_REF_URL:-}"
CYTOBED="$OUTDIR/cytoBandIdeo.bed"
CYTOBB="$OUTDIR/cytoBandIdeo.bigBed"
CYTO_AS="${CYTO_AS:-$OUTDIR/cytoBand.as}"
GC_WINDOW="${GC_WINDOW:-5}"
RNA_THREADS="${RNA_THREADS:-8}"
HIFI_THREADS="${HIFI_THREADS:-$RNA_THREADS}"

# Explicit GFF arguments take priority. Otherwise discover matching files in
# the normalized annotation folder, the original folder, or beside PREFIX.
# Prefer GFF3 over GFF when both share the same stem.
ANNOTATIONS=()
if (( $# > 2 )); then
    ANNOTATIONS=("${@:3}")
else
    shopt -s nullglob
    if [[ -n "${ANNOTATION_DIR:-}" ]]; then
        ann_dir="$ANNOTATION_DIR"
        [[ ! -d "$ann_dir/gff3" ]] || ann_dir="$ann_dir/gff3"
        [[ -d "$ann_dir" ]] || { echo "ERROR: annotation directory not found: $ann_dir" >&2; exit 1; }
        annotation_dirs=("$ann_dir")
    else
        annotation_dirs=("$OUTDIR/genomeHubAnnot_normalized/gff3"
                         "$OUTDIR/genomeHubAnnot/gff3"
                         "$OUTDIR")
    fi
    genome_name=$(basename -- "$PREFIX")
    for ann_dir in "${annotation_dirs[@]}"; do
        [[ -d "$ann_dir" ]] || continue
        candidates=("$ann_dir/$genome_name".*.gff3 "$ann_dir/$genome_name".*.gff)
        for candidate in "${candidates[@]}"; do
            [[ -f "$candidate" ]] || continue
            if [[ "$candidate" == *.gff && -f "${candidate%.gff}.gff3" ]]; then
                continue
            fi
            ANNOTATIONS+=("$candidate")
        done
        (( ${#ANNOTATIONS[@]} == 0 )) || break
    done
    shopt -u nullglob
    # Retain support for existing legacy .bb files without GFF inputs.
    if (( ${#ANNOTATIONS[@]} == 0 )) && [[ -z "${ANNOTATION_DIR:-}" ]]; then
        ANNOTATIONS=("${PREFIX}.BRAKER1.gff" "${PREFIX}.BRAKER2.gff" "${PREFIX}.BRAKER4.gff")
    fi
fi

# Required helper and input: stop before creating any outputs.
if [[ ! -f "$SCRIPT_DIR/generate_trackdb.py" ]]; then
    echo "ERROR: missing helper: $SCRIPT_DIR/generate_trackdb.py" >&2
    exit 1
fi
if [[ ! -f "$FASTA" ]]; then
    echo "ERROR: FASTA file not found: $FASTA" >&2
    exit 1
fi

for value in "$GC_WINDOW" "$RNA_THREADS" "$HIFI_THREADS"; do
    if [[ ! "$value" =~ ^[1-9][0-9]*$ ]]; then
        echo "ERROR: GC_WINDOW, RNA_THREADS and HIFI_THREADS must be positive integers" >&2
        exit 1
    fi
done

# Refuse to overwrite the source template; warn if the default is absent.
if [[ -e "$TRACKDB_TEMPLATE" && "$TRACKDB_TEMPLATE" -ef "$TRACKDB_OUT" ]] ||
   [[ "$(realpath -m -- "$TRACKDB_TEMPLATE")" == "$(realpath -m -- "$TRACKDB_OUT")" ]]; then
    echo "ERROR: TRACKDB_TEMPLATE and TRACKDB_OUT must be different files" >&2
    exit 1
fi
if [[ -n "$CRAM_REF_URL" && ! "$CRAM_REF_URL" =~ ^https?://.*%s ]]; then
    echo "ERROR: CRAM_REF_URL must be an HTTP(S) URL containing %s" >&2
    exit 1
fi

mkdir -p -- "$OUTDIR"
tmp=$(mktemp -d "$OUTDIR/.prepare_ucsc_genome.XXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
# Keep external sort spill files on the output filesystem, not in /tmp.
SORT_TMPDIR="${SORT_TMPDIR:-$tmp}"
if [[ ! -d "$SORT_TMPDIR" || ! -w "$SORT_TMPDIR" ]]; then
    echo "ERROR: temporary directory unavailable: $SORT_TMPDIR" >&2
    exit 1
fi

log()  { printf '%s\n' "$*"; }
warn() { printf 'WARNING: %s\n' "$*" >&2; }

# Using mamba run avoids requiring an interactive shell activation.
run() {
    mamba run -n "$ENV" "$@"
}

# Print a message and return true only if output does not exist.
needs() {
    if [[ -e "$1" ]]; then
        log "Skipping $1: already exists"
        return 1
    fi
    log "Creating $1"
    return 0
}

# Only publish after successful generation; keep unfinished data in tmp.
publish() {
    if [[ ! -s "$1" ]]; then
        echo "ERROR: missing or empty output: $1" >&2
        exit 1
    fi
    mv -- "$1" "$2"
}

# 1. Genome sequence and chromosome sizes
if needs "$TWOBIT"; then
    run faToTwoBit "$FASTA" "$tmp/genome.2bit"
    publish "$tmp/genome.2bit" "$TWOBIT"
fi

if needs "$CHROMSIZES"; then
    # Write directly to a file so mamba's stdout cannot affect the data.
    run twoBitInfo "$TWOBIT" "$tmp/sizes.raw"
    sort -k2,2nr "$tmp/sizes.raw" > "$tmp/chrom.sizes"
    publish "$tmp/chrom.sizes" "$CHROMSIZES"
fi

# 2. Ideogram: one uniformly stained band per sequence
if needs "$CYTOBED"; then
    awk 'BEGIN{OFS="\t"} {print $1,0,$2,$1,"gneg"}' "$CHROMSIZES" |
        sort -T "$SORT_TMPDIR" -k1,1 -k2,2n > "$tmp/cyto.bed"
    publish "$tmp/cyto.bed" "$CYTOBED"
fi

if needs "$CYTOBB"; then
    if [[ ! -f "$CYTO_AS" ]]; then
        # Standard five-field cytoband schema.
        CYTO_AS="$tmp/cytoBand.as"
        cat > "$CYTO_AS" <<'AS'
table cytoBand
"Chromosome ideogram bands"
    (
    string chrom;       "Chromosome"
    uint chromStart;    "Start position"
    uint chromEnd;      "End position"
    string name;        "Band name"
    string gieStain;    "Giemsa stain"
    )
AS
    fi
    run bedToBigBed -tab -type=bed4+1 -as="$CYTO_AS" \
        "$CYTOBED" "$CHROMSIZES" "$tmp/cyto.bb"
    publish "$tmp/cyto.bb" "$CYTOBB"
fi

# 3. AGP, assembly components and gaps
# Prefer an existing AGP (e.g. from YaHS) over reconstructing one from FASTA.
if needs "$AGP"; then
    if [[ -x "$AGP_GENERATOR" ]]; then
        "$AGP_GENERATOR" "$FASTA" "$tmp/genome.agp"
        publish "$tmp/genome.agp" "$AGP"
    elif [[ -f "$AGP_GENERATOR" ]]; then
        python3 "$AGP_GENERATOR" "$FASTA" "$tmp/genome.agp"
        publish "$tmp/genome.agp" "$AGP"
    else
        warn "AGP generator unavailable: $AGP_GENERATOR; skipping AGP generation"
    fi
fi

# Create separate BED6 (components) and BED4 (gaps) tracks.
# AGP is 1-based inclusive; BED starts are 0-based.
# AGP N and U both denote gaps; the eighth field stores linkage.
if [[ -f "$AGP" ]]; then
    # Fail with the AGP line number before converting invalid coordinates to
    # unsigned BED fields. The AGP may describe a subset of the assembly.
    awk '
        NR==FNR { size[$1]=$2; next }
        /^[[:space:]]*#/ || /^[[:space:]]*$/ { next }
        NF!=9 || !($1 in size) || $2 !~ /^[0-9]+$/ ||
        $3 !~ /^[0-9]+$/ || $2<1 || $3<$2 || $3>size[$1] {
            printf "ERROR: invalid AGP row %d: %s\n", FNR, $0 > "/dev/stderr"
            invalid=1
        }
        END { exit invalid }
    ' "$CHROMSIZES" "$AGP"
    if needs "${BASE}.assembly.bed"; then
        awk 'BEGIN{OFS="\t"} !/^[[:space:]]*#/ && NF>=9 && $5!="N" && $5!="U" {
            strand=($9=="+" || $9=="-") ? $9 : "."
            print $1,$2-1,$3,$6,0,strand
        }' "$AGP" | sort -T "$SORT_TMPDIR" -k1,1 -k2,2n > "$tmp/assembly.bed"
        mv -- "$tmp/assembly.bed" "${BASE}.assembly.bed"
    fi
    if needs "${BASE}.gap.bed"; then
        awk 'BEGIN{OFS="\t"} !/^[[:space:]]*#/ && NF>=8 && ($5=="N" || $5=="U") {
            print $1,$2-1,$3,$8
        }' "$AGP" | sort -T "$SORT_TMPDIR" -k1,1 -k2,2n > "$tmp/gap.bed"
        mv -- "$tmp/gap.bed" "${BASE}.gap.bed"
    fi
else
    warn "AGP unavailable: $AGP"
fi

# An assembly may have no gaps. Do not attempt to encode an empty BED.
for kind in assembly gap; do
    bed="${BASE}.${kind}.bed"
    bb="${BASE}.${kind}.bb"
    if needs "$bb"; then
        if [[ -s "$bed" ]]; then
            type=bed4
            [[ "$kind" != assembly ]] || type=bed6
            run bedToBigBed -verbose=0 -tab -type="$type" \
                "$bed" "$CHROMSIZES" "$tmp/$kind.bb"
            publish "$tmp/$kind.bb" "$bb"
        else
            warn "No $kind intervals available; skipping $bb"
        fi
    fi
done

# 4. RepeatMasker annotation
if needs "${BASE}.RepeatMasker.bb"; then
    if [[ -f "$RMSK" ]]; then
        run convert2bed -i rmsk < "$RMSK" |
            cut -f1,2,3,4 | sort -T "$SORT_TMPDIR" -k1,1 -k2,2n > "$tmp/repeats.bed"
        if [[ -s "$tmp/repeats.bed" ]]; then
            run bedToBigBed -tab -type=bed4 \
                "$tmp/repeats.bed" "$CHROMSIZES" "$tmp/repeats.bb"
            publish "$tmp/repeats.bb" "${BASE}.RepeatMasker.bb"
        else
            warn "No RepeatMasker intervals found"
        fi
        rm -f -- "$tmp/repeats.bed"
    else
        warn "RepeatMasker input not found: $RMSK"
    fi
fi

# 5. Gene annotations: GFF/GFF3 -> GTF -> genePred -> sorted BED12 -> bigBed
# Reuse existing GTF files; remove old unindexed annotation .bb files before
# running this version. Newly created annotation bigBeds include a name index.
for gff in "${ANNOTATIONS[@]}"; do
    stem="${gff%.*}"
    gtf="${stem}.gtf"
    bb="${stem}.bb"

    if [[ -e "$bb" ]]; then
        log "Skipping $bb: already exists"
        continue
    fi

    if needs "$gtf"; then
        if [[ ! -f "$gff" ]]; then
            warn "Annotation not found: $gff"
            continue
        fi
        run gffread -o "$tmp/annotation.gtf" -T "$gff"
        publish "$tmp/annotation.gtf" "$gtf"
    fi

    log "Creating $bb"
    run gtfToGenePred "$gtf" "$tmp/annotation.gp"
    run genePredCheck "$tmp/annotation.gp"
    run genePredToBed "$tmp/annotation.gp" "$tmp/annotation.bed"
    sort -T "$SORT_TMPDIR" -k1,1 -k2,2n "$tmp/annotation.bed" > "$tmp/annotation.sorted.bed"
    run bedToBigBed -tab -type=bed12 -extraIndex=name \
        "$tmp/annotation.sorted.bed" "$CHROMSIZES" "$tmp/annotation.bb"
    publish "$tmp/annotation.bb" "$bb"
    rm -f -- "$tmp/annotation.gp" "$tmp/annotation.bed" "$tmp/annotation.sorted.bed"
done

# 6. GC percentage: 5-base windows by default.
GC_BW="${PREFIX}.gc${GC_WINDOW}Base.bw"
if needs "$GC_BW"; then
    run hgGcPercent -wigOut -doGaps -file=stdout -win="$GC_WINDOW" -verbose=0 \
        "${PREFIX}.gc" "$TWOBIT" | gzip -c > "$tmp/gc.wig.gz"
    run wigToBigWig "$tmp/gc.wig.gz" "$CHROMSIZES" "$tmp/gc.bw"
    publish "$tmp/gc.bw" "$GC_BW"
    rm -f -- "$tmp/gc.wig.gz"
fi

# 7. Coverage tracks from coordinate-sorted CRAM files. Streaming BAM
# into genomecov avoids sorting one BED record per alignment block.
# -split ignores introns (N) and deletions (D) in the CIGAR string.
coverage_track() {
    local cram="$1" bw="$2" label="$3" threads="$4"

    if ! needs "$bw"; then
        return 0
    fi
    if [[ ! -f "$cram" ]]; then
        warn "$label CRAM not found: $cram"
        return 0
    fi

    # The FASTA must be the reference used when encoding the CRAM.
    if [[ ! -s "${FASTA}.fai" ]]; then
        run samtools faidx "$FASTA"
    fi

    if ! run samtools view -H -T "$FASTA" "$cram" |
        awk -F '\t' '$1=="@HD" {
            for (i=2; i<=NF; i++) if ($i=="SO:coordinate") sorted=1
        } END {exit !sorted}'; then
        echo "ERROR: $label CRAM must have a coordinate-sorted header: $cram" >&2
        return 1
    fi

    run samtools view -@ "$threads" -u -T "$FASTA" "$cram" |
        run bedtools genomecov -ibam stdin -bg -split |
        sort -T "$SORT_TMPDIR" -k1,1 -k2,2n > "$tmp/coverage.bedGraph"

    if [[ -s "$tmp/coverage.bedGraph" ]]; then
        run bedGraphToBigWig "$tmp/coverage.bedGraph" "$CHROMSIZES" "$tmp/coverage.bw"
        publish "$tmp/coverage.bw" "$bw"
    else
        warn "No $label coverage intervals found"
    fi
    rm -f -- "$tmp/coverage.bedGraph"
}

coverage_track "$CRAMRNASeq" "${PREFIX}.RNASeq.bw" "RNA-seq" "$RNA_THREADS"
coverage_track "$CRAMHiFi" "${PREFIX}.HiFi.bw" "HiFi" "$HIFI_THREADS"

# 8. Register the actual HiFi read alignments (not just coverage).
# CRAM needs a CRAI index plus access to the original reference via RefGet.
HIFI_INDEX=""
if [[ -s "$CRAMHiFi" ]]; then
    HIFI_INDEX="${CRAMHiFi}.crai"
    if [[ ! -s "$HIFI_INDEX" ]]; then
        legacy_index="${CRAMHiFi%.cram}.crai"
        if [[ -s "$legacy_index" ]]; then
            HIFI_INDEX="$legacy_index"
        else
            log "Indexing HiFi CRAM: $CRAMHiFi"
            run samtools index -@ "$HIFI_THREADS" -o "$tmp/hifi.crai" "$CRAMHiFi"
            publish "$tmp/hifi.crai" "$HIFI_INDEX"
        fi
    fi
fi

# 9. Generate trackDb, groups.txt and track descriptions from actual nonempty outputs.
python3 "$SCRIPT_DIR/generate_trackdb.py" "$PREFIX" \
    --template "$TRACKDB_TEMPLATE" --output "$TRACKDB_OUT" \
    --base "$BASE" --cyto "$CYTOBB" --gc-window "$GC_WINDOW" --gc-bw "$GC_BW" \
    --hifi-cram "$CRAMHiFi" --hifi-index "$HIFI_INDEX" --ref-url "$CRAM_REF_URL" \
    --annotation-name-indexed --annotations "${ANNOTATIONS[@]}"

log "Done."

