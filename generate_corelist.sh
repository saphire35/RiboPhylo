#!/bin/bash
if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <directory>"
    exit 1
fi
DIRECTORY=$1
OUTPUT_FILE=corelist

if [ ! -d "$DIRECTORY" ]; then
    echo "error: directory does not exist."
    exit 1
fi

find "$DIRECTORY" -type f \( -name "*.fna" -o -name "*.fasta" -o -name "*.faa" \) | \

sed -E 's|.*/([^/]+)\.[^.]+$|\1|' | \
sed -E 's/^([^_]+_[^_]+).*/\1/' |
sed 's/GC[A/F]_//g' > "$OUTPUT_FILE"
echo "The name of the genomes have been written in '$OUTPUT_FILE'"
