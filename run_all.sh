#!/bin/bash

# dossier contenant les instances
DIR="rudy_all"

# script python
SCRIPT="ColumnGeneration.py"

for file in "$DIR"/w*; do
    echo "Processing $file"
    python3 "$SCRIPT" "$file"
done

echo "All instances processed."
