#!/usr/bin/env bash
# run.sh - build the Docker image, run tests, then run the coverage pipeline
#
# Usage:
#   ./run.sh -c data/sample.cram -r data/reference.fa -o logs/
#   ./run.sh -c data/sample.cram -r data/reference.fa -o logs/ --min-mapq 20 --min-baseq 20 --threads 8

set -euo pipefail

IMAGE="cram_coverage:latest"

CRAM=""
REF=""
OUTDIR=""
EXTRA_ARGS=()

while [[ $# -gt 0 ]]; do
    case "$1" in
        -c|--cram)      CRAM="$2";   shift 2 ;;
        -r|--reference) REF="$2";    shift 2 ;;
        -o|--outdir)    OUTDIR="$2"; shift 2 ;;
        *)              EXTRA_ARGS+=("$1"); shift ;;
    esac
done

if [[ -z "$CRAM" || -z "$REF" || -z "$OUTDIR" ]]; then
    echo "Usage: $0 -c data/sample.cram -r data/reference.fa -o output_dir/ [--min-mapq INT] [--min-baseq INT] [--threads INT]"
    exit 1
fi

CRAM=$(realpath "$CRAM")
REF=$(realpath "$REF")
mkdir -p "$OUTDIR"
OUTDIR=$(realpath "$OUTDIR")

CRAM_DIR=$(dirname "$CRAM")
REF_DIR=$(dirname "$REF")

echo "Building Docker image: $IMAGE"
docker build -t "$IMAGE" .

echo "Running tests"
docker run --rm "$IMAGE" python3 -m pytest tests.py -v

echo "Running coverage pipeline"
docker run --rm \
    -v "${CRAM_DIR}:/data/cram:ro" \
    -v "${REF_DIR}:/data/ref" \
    -v "${OUTDIR}:/data/output" \
    "$IMAGE" \
    python3 main.py \
    --cram "/data/cram/$(basename "$CRAM")" \
    --reference "/data/ref/$(basename "$REF")" \
    --outdir "/data/output" \
    "${EXTRA_ARGS[@]}"

echo "Output written to: $OUTDIR"n  