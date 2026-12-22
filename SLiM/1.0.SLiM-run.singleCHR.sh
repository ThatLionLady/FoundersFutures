#!/bin/bash
set -euo pipefail

########################################
# Setup and Logging
########################################

# Save log in directory command was launched from
LAUNCH_DIR=$(pwd)
mkdir -p "${LAUNCH_DIR}/Logs/"
SCRIPT=$(basename "$0")
SCRIPT=${SCRIPT%.*}  # Removes the file extension (whatever it is)
LOG="${LAUNCH_DIR}/Logs/$(date '+%Y%m%d_%H%M%S')_$(hostname)_${SCRIPT}.log"

# Log Header
{ 
    echo "Script: $0"
    echo "Started: $(date)"
    echo "Host: $(hostname)"
    echo
} > ${LOG}

########################################
# Environment Check
########################################

REQUIRED_TOOLS=("slim" "awk")

for tool in "${REQUIRED_TOOLS[@]}"; do
    if ! command -v "$tool" &> /dev/null; then
        echo "[ERROR] Required tool '$tool' not found in PATH." | tee -a "$LOG"
        exit 1
    fi
done

# Specific version of slim

REQUIRED_SLIM_VERSION="4.3"

SLIM_VERSION=$(
    slim --version |
    head -n1 |
    awk '{print $2}'
)

if [ "$(printf '%s\n' "$REQUIRED_SLIM_VERSION" "$SLIM_VERSION" | sort -V | head -n1)" != "$REQUIRED_SLIM_VERSION" ]; then
    echo "[ERROR] slim >= ${REQUIRED_SLIM_VERSION} required, found ${SLIM_VERSION}"
    exit 1
fi

########################################
# Functions
########################################

end_function(){

    # At the beginning of what is to be tracked:
    # Record the start time for end_function
    # START_TIME=$(date +%s)

    # Record the end time
    END_TIME=$(date +%s)

    # Calculate the total execution time in seconds
    EXECUTION_TIME=$((END_TIME - START_TIME))

    # Calculate hours, minutes, and remaining seconds
    HOURS=$((EXECUTION_TIME / 3600))
    MINUTES=$((EXECUTION_TIME % 3600 / 60))
    SECONDS=$((EXECUTION_TIME % 60))

    # Print the execution time
    echo "[$(date '+%F %T')]: $1 completed in ${HOURS}:${MINUTES}:${SECONDS}"
    echo "----------------------------------------"
    echo

}

export -f end_function

START_TIME=$(date +%s)

########################################
# Redirect all output after header to log
########################################

# This sends all stdout + stderr to both the terminal and the log.
exec > >(tee -a "$LOG") 2>&1

########################################
# Error & Signal Traps
########################################

# Log error messages automatically
trap 'echo "[ERROR] $(date): Script failed at line $LINENO (exit code: $?)" ' ERR

# Clean exit on Ctrl+C or job termination
cleanup() {
    echo "[INFO] $(date): Received termination signal. Cleaning up..."
    # Example cleanup steps: rm -f temp_*
    pkill -P $$ 2>/dev/null || true          # the run_one subshells
    pkill -g 0 -x slim 2>/dev/null || true   # the slim processes in THIS process group
    end_function "Script (terminated early)"
    exit 1
}
trap cleanup SIGINT SIGTERM

########################################
# Argument Check
########################################

# Chromosome Info
CHR="A1"

# File Info
MODELS_DIR="Script-Backup/SLiM/Models/"
IN_DIR="Script-Backup/SLiM/F&F_Input/"

# SLiM Run Info
CYCLES=100
ITER=10
JOBS=20

echo "SLiM Forward Simulations of:"
echo "CHROMOSOME $CHR"
echo "for $CYCLES CYCLES"
echo "over $ITER ITERATIONS"
echo "running ${JOBS} JOBS in parallel"

OUT=${LAUNCH_DIR}/Output
mkdir -p ${OUT}

echo "Output Written to:"
echo ${OUT}
echo

########################################
# Script
########################################

echo "##################################################"
echo "$(date): Running Input File Checks ${CHR}"

# Check that required input files exist
TRUE_FOUNDERS="${IN_DIR}${CHR}.TrueFounders.vcf"
REINTRODUCED="${IN_DIR}${CHR}.Reintroduced.vcf"
SUPPLEMENT1="${IN_DIR}${CHR}.SAB-supplement.vcf"
SUPPLEMENT2="${IN_DIR}${CHR}.LMP-supplement.vcf"

# Reintro = Reintroduced (N = 18)
if [[ ! -f "${REINTRODUCED}" ]]; then
    echo "*** Missing file: ${REINTRODUCED}"
    exit 1
fi    

# noSupp = True Founders -> no Supplementation (N = 19)
if [[ ! -f "${TRUE_FOUNDERS}" ]]; then
    echo "*** Missing file: ${TRUE_FOUNDERS}"
    exit 1
fi

# wSupp (N = 19 + 2) = Supplementation (N = 2)
if [[ ! -f "${SUPPLEMENT1}" ]]; then
    echo "*** Missing file: ${SUPPLEMENT1}"
    exit 1
fi

# duoSupp (N = 19 + 2 + 2) = Supplementation (N = 2)
if [[ ! -f "${SUPPLEMENT2}" ]]; then
    echo "*** Missing file: ${SUPPLEMENT2}"
    exit 1
fi

echo "All files exist."
echo

echo "##################################################"
echo "$(date): Running SLiM on Chromosome ${CHR}"
echo

# Each run goes in its own subshell so cwd changes stay local and runs can overlap.
run_one() {
    local MODEL="$1" ITERATION="$2" MODEL_FILE="$3"
    local DIR="${OUT}/${MODEL}"
    local RUNLOG="${DIR}/${MODEL}_${CHR}_${ITERATION}.log"
    local T0; T0=$(date +%s)
    echo " -- ${MODEL} Run${ITERATION} START $(date '+%F %T')"
    if ( cd "${DIR}" && slim -d I=${ITERATION} "${MODEL_FILE}" ) > "${RUNLOG}" 2>&1; then
        echo "  - ${MODEL} Run${ITERATION} DONE   $(( $(date +%s) - T0 ))s"
    else
        echo "*** ${MODEL} Run${ITERATION} FAILED $(( $(date +%s) - T0 ))s  see ${RUNLOG}"
    fi
}

# Run Models
for MODEL in Reintro noSupp w1Supp duoSupp OffTake; do

    MODEL_FILE=${MODELS_DIR}/${MODEL}Sim${CYCLES}_vcf.slim

    if [[ ! -f "${MODEL_FILE}" ]]; then
        echo "*** Missing file: ${MODEL_FILE}"
        continue
    fi

    echo "${MODEL} --- Queueing ${ITER} iterations with ${MODEL_FILE}"
    mkdir -p "${OUT}/${MODEL}/"

    for ITERATION in $(seq 0 $((ITER - 1))); do

        # Check and skip if iteration already run
        if [[ -f "${OUT}/${MODEL}/Run${ITERATION}/${CYCLES}_slimout.txt" ]]; then
            echo "INFO: ${MODEL} Run${ITERATION} already complete, skipping."
            continue
        fi

        while (( $(jobs -rp | wc -l) >= JOBS )); do sleep 5; done
        run_one "${MODEL}" "${ITERATION}" "${MODEL_FILE}" &

    done

done

wait
echo "--- $(date): ALL RUNS COMPLETE"
echo


echo "##################################################"
echo "$(date): Compiling Ne"
echo

# Output file
OUTPUT="Sim${CYCLES}_compiled_data.csv"

# Print header to output file
echo "Chr,Sim,Run,cycle,N(t-1),N(t),heterozygosity" > "$OUTPUT"

START_TIME=$(date +%s)

    # Loop through specified directories
    for SIM_DIR in ${OUT}/*/ ; do
        if [[ -d "$SIM_DIR" ]]; then
            SIM_NAME=$(basename "$SIM_DIR" | cut -c1 | tr '[:lower:]' '[:upper:]')
            
            # Loop through Run directories inside each sim directory
            for RUN_DIR in "$SIM_DIR"/Run*/; do
                RUN_NAME=$(basename "$RUN_DIR" | sed 's/[^0-9]//g')  # Extract only the numeric part

                # Set the correct data file
                DATA_FILE="${RUN_DIR}Ne_log.csv"

                if [[ -f "$DATA_FILE" ]]; then
                    awk -v chr="$CHR" -v sim="$SIM_NAME" -v run="$RUN_NAME" 'NR>1 {print chr "," sim "," run "," $0}' "$DATA_FILE" >> "$OUTPUT"
                else
                    echo "*** Warning: No Ne_log.csv file found in $RUN_DIR"
                fi
            done
        else
            echo "*** Warning: Directory $SIM_DIR not found"
        fi

    done

end_function "Data compilation: $OUTPUT"
