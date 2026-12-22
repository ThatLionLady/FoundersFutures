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
TIME=$(date '+%Y%m%d_%H%M%S')
LOG="${LAUNCH_DIR}/Logs/${TIME}_$(hostname)_${SCRIPT}.log"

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

REQUIRED_TOOLS=("VCF2PCACluster" "parallel")

for tool in "${REQUIRED_TOOLS[@]}"; do
    if ! command -v "$tool" &> /dev/null; then
        echo "[ERROR] Required tool '$tool' not found in PATH." | tee -a "$LOG"
        exit 1
    fi
done

########################################
# Parallelism
########################################

# Sized for a 15-core instance: THREADS x JOBS = 15. The loop used to be serial
# with -Threads 4, so 11 cores sat idle. VCF2PCACluster holds the genotype
# matrix in memory (~0.5-2 GB per VCF at plateau population size), so if this
# instance is RAM-limited drop JOBS before dropping THREADS.
THREADS=3
JOBS=5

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

}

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
    end_function "Script (terminated early)"
    exit 1
}
trap cleanup SIGINT SIGTERM

########################################
# Script
########################################

mkdir -p PCAs

run_one(){
    SIM_NAME=$1
    RUN_NAME=$2
    CYCLE=$3
    VCF=$4

    BFILE=A1_${SIM_NAME}${RUN_NAME}_${CYCLE}
    OUT=PCAs/${BFILE}

    if [[ -s ${OUT}.eigenval ]]; then
        echo "INFO: Skipping ${BFILE}. ${OUT}.eigenval exists."
        return 0
    fi

    echo "STARTING $(date): ${BFILE}"
    START_TIME=$(date +%s)
    VCF2PCACluster --InVCF ${VCF} --OutPut ${OUT} -Threads ${THREADS}
    end_function "${BFILE} PCA" >> "Logs/${TIME}_$(hostname)_timing.log"

    if [[ -s ${OUT}.eigenval ]]; then
        echo "COMPLETE $(date): ${BFILE}"
    else
        echo "ERROR: ${BFILE} produced no eigenval"
        return 1
    fi
}
export -f run_one end_function
export THREADS TIME

# One task list over every model, run and cycle for a single `parallel` call

TASKS=$(mktemp)
NTASK=0
for SIM_DIR in Output/*; do
    [[ -d "${SIM_DIR}" ]] || continue
    SIM_NAME=$(basename "${SIM_DIR}" | cut -c1 | tr '[:lower:]' '[:upper:]')
    for RUN_DIR in $SIM_DIR/Run*/; do
        RUN_NAME=$(basename "$RUN_DIR" | sed 's/[^0-9]//g')
        for CYCLE in $(seq 5 5 100); do
            VCF=${RUN_DIR}${CYCLE}_SLiM_output.T.m0.vcf
            if [[ -f "${VCF}" ]]; then
                echo "${SIM_NAME} ${RUN_NAME} ${CYCLE} ${VCF}" >> "${TASKS}"
                NTASK=$((NTASK + 1))
            else
                echo "ERROR: ${VCF} not found"
            fi
        done
    done
done

echo "$(date): ${NTASK} VCFs to process, ${JOBS} concurrent x ${THREADS} threads"
parallel -j ${JOBS} --colsep ' ' run_one {1} {2} {3} {4} :::: "${TASKS}" \
    || echo "$(date) WARNING: one or more VCFs failed; grep ERROR in this log"
rm -f "${TASKS}"

end_function "PCA (all ${NTASK} VCFs)"
