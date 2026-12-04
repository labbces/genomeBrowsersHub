#!/usr/bin/env bash
# Normalize annotation sources and prefix FASTA identifiers with the tool name.
set -euo pipefail
export LC_ALL=C
shopt -s nullglob

usage() {
    cat <<'HELP'
Usage:
  bash normalize_annotations.sh INPUT_DIR [OUTPUT_DIR]
  bash normalize_annotations.sh --in-place INPUT_DIR

Input:  INPUT_DIR/gff3/*.TOOL.gff3
        INPUT_DIR/fasta/*.TOOL.{cds,pep}.fasta

Default output: INPUT_DIR_normalized/{gff3,fasta}
Original files remain unchanged unless --in-place is specified.
In-place mode creates a .bak copy of each changed file before replacement.
HELP
}

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

inplace=0
if [[ ${1:-} == --help || ${1:-} == -h ]]; then
    usage
    exit 0
fi
if [[ ${1:-} == --in-place ]]; then
    inplace=1
    shift
fi
if (( $# < 1 || $# > 2 || (inplace && $# != 1) )); then
    usage >&2
    exit 1
fi

input=$(realpath -e -- "$1")
[[ -d "$input/gff3" && -d "$input/fasta" ]] ||
    die "Expected gff3/ and fasta/ inside $input"
if (( inplace )); then
    output="$input"
else
    output=$(realpath -m -- "${2:-${input}_normalized}")
    [[ "$output" != "$input" ]] || die "Use --in-place to modify original files"
fi

gff_files=("$input"/gff3/*.gff3)
fasta_files=("$input"/fasta/*.cds.fasta "$input"/fasta/*.pep.fasta)
(( ${#gff_files[@]} + ${#fasta_files[@]} > 0 )) ||
    die "No matching .gff3, .cds.fasta or .pep.fasta files found"
mkdir -p -- "$output/gff3" "$output/fasta"

tmp=""
trap '[[ -z "$tmp" ]] || rm -f -- "$tmp"' EXIT

tool_name() {
    local name=$1 stem tool
    case "$name" in
        *.gff3)      stem=${name%.gff3} ;;
        *.cds.fasta) stem=${name%.cds.fasta} ;;
        *.pep.fasta) stem=${name%.pep.fasta} ;;
        *) die "Unexpected filename: $name" ;;
    esac
    [[ "$stem" == *.* ]] || die "Expected PREFIX.TOOL in $name"
    tool=${stem##*.}
    [[ "$tool" =~ ^[[:alnum:]_-]+$ ]] || die "Invalid tool name in $name"
    printf '%s\n' "$tool"
}

normalize() {
    local file=$1 type=$2 name tool dest
    [[ -f "$file" ]] || die "Not a regular file: $file"
    name=${file##*/}
    tool=$(tool_name "$name")
    dest="$output/$type/$name"
    if (( ! inplace )) && [[ -e "$dest" || -L "$dest" ]]; then
        die "Output already exists: $dest (choose a new output directory)"
    fi
    tmp=$(mktemp "$output/$type/.normalize.XXXXXX")

    if [[ "$type" == gff3 ]]; then
        # Keep comments, directives, empty lines and embedded FASTA intact.
        awk -v tool="$tool" 'BEGIN {FS=OFS="\t"}
            /^##FASTA([[:space:]]|$)/ {in_fasta=1}
            in_fasta || /^#/ || /^[[:space:]]*$/ {print; next}
            NF != 9 {
                printf "ERROR: %s:%d: expected 9 tab-separated GFF3 fields\n", FILENAME, FNR > "/dev/stderr"
                exit 1
            }
            {$2=tool; print}
        ' "$file" > "$tmp"
    else
        # Prefix only the first header identifier, preserving descriptions.
        # Avoid adding the same prefix twice.
        awk -v prefix="${tool}__" '
            /^>/ {
                if (length($0) == 1 || substr($0, 2, 1) ~ /[[:space:]]/) {
                    printf "ERROR: %s:%d: missing FASTA identifier\n", FILENAME, FNR > "/dev/stderr"
                    exit 1
                }
                if (index(substr($0, 2), prefix) != 1)
                    $0 = ">" prefix substr($0, 2)
            }
            {print}
        ' "$file" > "$tmp"
    fi

    chmod --reference="$file" "$tmp"
    if (( inplace )); then
        if cmp -s -- "$file" "$tmp"; then
            rm -- "$tmp"
            tmp=""
            printf 'Unchanged: %s\n' "$file"
            return
        fi
        [[ ! -e "$file.bak" && ! -L "$file.bak" ]] ||
            die "Backup already exists: $file.bak"
        cp -p -- "$file" "$file.bak"
    fi
    mv -- "$tmp" "$dest"
    tmp=""
    printf '%-8s %-12s %s\n' "$type" "$tool" "$dest"
}

for file in "${gff_files[@]}"; do normalize "$file" gff3; done
for file in "${fasta_files[@]}"; do normalize "$file" fasta; done
printf 'Done. Output: %s\n' "$output"

