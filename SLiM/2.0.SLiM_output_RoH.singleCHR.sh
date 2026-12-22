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

REQUIRED_TOOLS=("plink")

for tool in "${REQUIRED_TOOLS[@]}"; do
    if ! command -v "$tool" &> /dev/null; then
        echo "[ERROR] Required tool '$tool' not found in PATH." | tee -a "$LOG"
        exit 1
    fi
done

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
    end_function "Script (terminated early)"
    exit 1
}
trap cleanup SIGINT SIGTERM

########################################
# Argument Check
########################################

# Chromosome Info
CHR="A1"
FAI=References/LionRefs/LionRef.fasta.fai
LENGTH=$(awk -v chr="${CHR}" '$1 == chr {print $2}' "${FAI}")

# File Info
MODELS_DIR=Script-Backup/SLiM/Models/
IN_DIR="Script-Backup/SLiM/F&F_Input/"

# SLiM Run Info
CYCLES="100"
ITER=10

echo "SLiM Forward Simulations of:"
echo "CHROMOSOME $CHR"
echo "for $CYCLES CYCLES"
echo "over $ITER ITERATIONS"

OUT=${LAUNCH_DIR}/Output

mkdir -p ROH
mkdir -p PLINK

echo "Output Written to:"
echo ${LAUNCH_DIR}/ROH
echo ${LAUNCH_DIR}/PLINK
echo

########################################
# Script
########################################

echo "##################################################"
echo "$(date): Calculating ROH"
echo

    # Loop through specified directories
    for SIM_DIR in ${OUT}/* ; do
        if [[ -d "${SIM_DIR}" ]]; then
            SIM_NAME=$(basename "${SIM_DIR}" | cut -c1 | tr '[:lower:]' '[:upper:]')

            echo "STARTING $(date): ${CHR}_${SIM_NAME}" 
            
            # Loop through Run directories inside each sim directory
            for RUN_DIR in $SIM_DIR/Run*/; do
                RUN_NAME=$(basename "$RUN_DIR" | sed 's/[^0-9]//g')  # Extract only the numeric part

                echo "STARTING $(date): ${CHR}_${SIM_NAME}${RUN_NAME}" 

                for CYCLE in $(seq 5 5 100); do
                    VCF=${RUN_DIR}${CYCLE}_SLiM_output.T.m0.vcf # extract CYCLE from VCF file
                    BFILE=${CHR}_${SIM_NAME}${RUN_NAME}_${CYCLE}
                    OUT=ROH/ROH_${BFILE}

                    if [[ -f ${VCF} ]]; then

                        echo "STARTING $(date): ${CHR}_${SIM_NAME}${RUN_NAME}_${CYCLE}" 

                        plink --vcf ${VCF} --make-bed --out PLINK/${BFILE} --silent
                        plink --bfile PLINK/${BFILE} \
                            --allow-extra-chr \
                            --homozyg \
                            --homozyg-kb 300 \
                            --homozyg-snp 50 \
                            --homozyg-window-snp 50 \
                            --homozyg-density 50 \
                            --homozyg-gap 1000 \
                            --homozyg-window-het 3 \
                            --homozyg-window-missing 5 \
                            --homozyg-window-threshold 0.05 \
                            --silent \
                            --out ${OUT}

                        if [[ -f ${OUT}.hom.indiv ]]; then
                            echo "COMPLETE $(date): ${BFILE}" 
                        else
                            echo "ERROR: ${BFILE} failed to get ROH" 
                        fi
                    else
                        echo "ERROR: ${VCF} not found" 
                    fi
                done
                echo "COMPLETE $(date): ${CHR}_${SIM_NAME}${RUN_NAME}" 
                echo "---" 
            done
            echo "COMPLETE $(date): ${CHR}_${SIM_NAME}" 
            echo "----" 
        fi
    done
    
    end_function "ROH"