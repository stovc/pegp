#!/usr/bin/env bash
set -euo pipefail

RELEASE=232.0
OUTDIR=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --release|--out-dir)
            [[ $# -ge 2 ]] || { echo "Missing value for $1" >&2; exit 2; }
            if [[ "$1" == --release ]]; then RELEASE="$2"; else OUTDIR="$2"; fi
            shift 2
            ;;
        -h|--help)
            echo "Usage: $0 [--release 232.0] [--out-dir DIR]"
            exit 0
            ;;
        *) echo "Unknown argument: $1" >&2; exit 2 ;;
    esac
done

[[ "$RELEASE" =~ ^[0-9]+\.[0-9]+$ ]] || { echo "Use a release such as 232.0" >&2; exit 2; }
MAJOR="${RELEASE%%.*}"
RELEASE_DIR="r$RELEASE"
if [[ "${RELEASE#*.}" == 0 ]]; then RELEASE_DIR="r$MAJOR"; fi
OUTDIR="${OUTDIR:-data/genome_info/$RELEASE_DIR}"
mkdir -p "$OUTDIR"
LOCK="$OUTDIR/.metadata-download-lock"
mkdir "$LOCK" || { echo "Metadata cache is locked: $LOCK" >&2; exit 1; }
TEMP=""
cleanup() {
    if [[ -n "$TEMP" ]]; then rm -f -- "$TEMP"; fi
    rmdir -- "$LOCK"
}
trap cleanup EXIT

RELEASE_FILE="$OUTDIR/gtdb_release.txt"
if [[ -f "$RELEASE_FILE" ]]; then
    [[ "$(cat "$RELEASE_FILE")" == "$RELEASE" ]] || { echo "GTDB cache has a different release: $OUTDIR" >&2; exit 1; }
else
    for file in VERSION.txt bac120_metadata.tsv{,.gz} ar53_metadata.tsv{,.gz}; do
        if [[ -e "$OUTDIR/$file" ]]; then
            echo "Unversioned GTDB cache at $OUTDIR. Use a fresh --out-dir for release $RELEASE." >&2
            exit 1
        fi
    done
    printf '%s\n' "$RELEASE" > "$RELEASE_FILE"
fi

fetch() {
    local url="$1" filename="$2"
    if [[ ! -s "$OUTDIR/$filename" ]]; then
        TEMP=$(mktemp "$OUTDIR/.download.XXXXXX")
        wget -nv --tries=3 --timeout=60 -O "$TEMP" "$url"
        [[ -s "$TEMP" ]]
        mv -- "$TEMP" "$OUTDIR/$filename"
        TEMP=""
    fi
}

GTDB="https://data.gtdb.ecogenomic.org/releases/release$MAJOR/$RELEASE"
fetch "$GTDB/VERSION.txt" VERSION.txt
for domain in bac120 ar53; do
    archive="${domain}_metadata.tsv.gz"
    fetch "$GTDB/${domain}_metadata_r${MAJOR}.tsv.gz" "$archive"
    if [[ ! -s "$OUTDIR/${archive%.gz}" ]]; then
        TEMP=$(mktemp "$OUTDIR/.metadata.XXXXXX")
        gzip -dc -- "$OUTDIR/$archive" > "$TEMP"
        mv -- "$TEMP" "$OUTDIR/${archive%.gz}"
        TEMP=""
    fi
done

for domain in bacteria archaea; do
    for source in refseq genbank; do
        fetch "https://ftp.ncbi.nlm.nih.gov/genomes/$source/$domain/assembly_summary.txt" \
            "${domain}_${source}_assembly_summary.txt"
    done
done

echo "GTDB $RELEASE and NCBI assembly summaries are in $OUTDIR"
