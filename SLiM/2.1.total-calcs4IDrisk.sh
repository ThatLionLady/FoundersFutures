#!/bin/bash

total=0

# Output header
echo -e "Chromosome\tSimulation\tRun\tCycle\tN_samples" > counts4IDrisk.txt

# Loop through all ROH files
for file in ROH/ROH_*.hom; do
    if [[ -f "$file" ]]; then
        # Get the filename without path
        filename=$(basename "$file")

        # Remove extension and split parts
        name=${filename%.hom}  # remove .hom
        # Example: ROH_A1_N0_10 → parts=(ROH A1 N0 10)
        IFS='_' read -r prefix chr sim_run cycle <<< "$name"

        # Extract sim and run (e.g., sim_run=N0 → sim=N, run=0)
        sim="${sim_run:0:1}"
        run="${sim_run:1}"

        # Count unique IDs
        n=$(tail -n +2 "$file" | awk '{print $2}' | sort -u | wc -l)

        # Output result
        echo -e "${chr}\t${sim}\t${run}\t${cycle}\t${n}" >> counts4IDrisk.txt

        total=$((total + n))
    fi
done

echo "Total FROH calculations across all files: $total"
echo "Total FROH calculations: $total" > FROH_calculations.txt