#!/bin/bash

# dossier contenant les instances
DIR="Instances_MAX-CUT/rudy_all"

# script python
SCRIPT="ColumnGeneration.py"

for file in "$DIR"/*; do
    echo "Processing $file"
    python3 "$SCRIPT" "$file"
done

echo "All instances processed."
