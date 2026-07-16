#!/bin/bash

INSTANCES=(
    "g05_60.0"
    "g05_80.0"
    "g05_100.0"
    "pm1d_80.0"
    "pm1d_100.0"
    "pm1s_80.0"
    "pm1s_100.0"
    "pw01_100.0"
    "pw05_100.0"
    "pw09_100.0"
    "w01_100.0"
    "w05_100.0"
    "w09_100.0"
)

for instance in "${INSTANCES[@]}"; do
    echo "Exécution : $instance"
    python3 ColumnGeneration.py "Instances_MAX-CUT/rudy_all/$instance" 0
done