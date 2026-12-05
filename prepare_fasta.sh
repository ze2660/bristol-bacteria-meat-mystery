#!/usr/bin/env bash

mkdir -p bcteria._sequences

for outlet in outlet_*; do
    for file in "$outlet"/*.fasta; do
        filename=$(basename "$file")
        sed "s/^>/>${outlet}_/" "$file" > "bcteria._sequences/${outlet}_${filename}"
    done
done


cat bcteria._sequences/*.fasta > all_sequences.fasta
grep -c '^>' all_sequences.fasta
