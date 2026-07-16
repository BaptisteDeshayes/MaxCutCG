#!/bin/bash

# dossier contenant les instances
DIR="Instances_MAX-CUT/rudy_all"
PARAMS=(0 0.2 0.5 0.8)
Instances=("Instances_MAX-CUT/biqbin_instances/G1_graph.txt"
"Instances_MAX-CUT/biqbin_instances/G10_graph.txt"
"Instances_MAX-CUT/biqbin_instances/G20_graph.txt")

# script python
SCRIPT="ColumnGeneration.py"

for file in "${Instances[@]}"; do
    
    for i in "${PARAMS[@]}"; do
        echo "Processing with $file smoothing value $i"
        python3 "$SCRIPT" "$file" "$i"
    done
done

echo "All instances processed."
