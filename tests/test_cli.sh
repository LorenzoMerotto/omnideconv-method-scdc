#!/usr/bin/env bash
set -euo pipefail


IMAGE="omnideconv-dwls:test"


docker build -t "$IMAGE" .


# Run deconvolution on example data
mkdir -p out
rm -f out/preds.tsv || true


docker run --rm \
    -v "$PWD/example_data":/data:ro \   
    -v "$PWD/out":/out \
    "$IMAGE" \
    run_deconvolution \
    --bulk /data/bulk.tsv \
    --signature /data/signature.tsv \
    --output_deconvolution /out/preds.tsv \
    --n-threads 2


# Basic assertions
[ -s out/preds.tsv ] || (echo "No output produced" && exit 1)
head -n 1 out/preds.tsv | grep -E " Tcell Bcell$" >/dev/null