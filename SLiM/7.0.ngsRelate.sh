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

REQUIRED_TOOLS=("ngsRelate" "bcftools" "parallel")

for tool in "${REQUIRED_TOOLS[@]}"; do
    if ! command -v "$tool" &> /dev/null; then
        echo "[ERROR] Required tool '$tool' not found in PATH." | tee -a "$LOG"
        exit 1
    fi
done

########################################
# Parallelism
########################################

# ngsRelate threads x concurrent VCFs. The loop used to be serial with -p 10,
# so only 10 of the machine's cores were ever busy. Keep THREADS*JOBS at or
# just under the core count; shift the split toward JOBS if the per-VCF timings
# in Logs/*_timing.log show poor scaling with threads.
THREADS=5
JOBS=6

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

mkdir -p Relatedness Lists

echo "##################################################"
echo "$(date): Running Relatedness on SLiM Output"

run_one(){
    SIM_NAME=$1
    RUN_NAME=$2
    CYCLE=$3
    VCF=$4

    BFILE=A1_${SIM_NAME}${RUN_NAME}_${CYCLE}
    OUT=Relatedness/rel_${BFILE}.res
    LIST=Lists/samples_A1_${SIM_NAME}${RUN_NAME}_${CYCLE}.txt

    if [[ ! -s "${LIST}" ]]; then
        bcftools query -l "${VCF}" > "${LIST}"
    fi

    if [[ -s ${OUT} ]]; then
        echo "Skipping $(date): ${BFILE} already done"
        return 0
    fi

    echo "STARTING $(date): ${BFILE}"
    START_TIME=$(date +%s)
    ngsRelate -h "${VCF}" -A AF -T GT -c 1 -O "${OUT}" -p ${THREADS}
    end_function "${BFILE} relatedness" >> "Logs/${TIME}_$(hostname)_timing.log"

    if [[ -s ${OUT} ]]; then
        echo "COMPLETE $(date): ${BFILE}"
    else
        echo "ERROR: ${BFILE} failed to get relatedness"
        return 1
    fi
}
export -f run_one end_function
export THREADS TIME

# Build task list to do one `parallel` call covers every model, run, and cycle.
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

echo "##################################################"
echo "$(date): Running Relatedness on Input"
echo

IN_DIR="Script-Backup/SLiM/F&F_Input/"
TRUE_FOUNDERS="${IN_DIR}A1.TrueFounders.vcf"
REINTRODUCED="${IN_DIR}A1.Reintroduced.vcf"

for SIM_NAME in R N W D O; do
    if [[ "${SIM_NAME}" == "R" ]]; then
        VCF=$REINTRODUCED
        SRC=""
    else
        VCF=$TRUE_FOUNDERS
        SRC=$([[ "${SIM_NAME}" == "N" ]] && echo "" || echo "Relatedness/rel_A1_N0_0.res")
    fi

    OUT=Relatedness/rel_A1_${SIM_NAME}0_0.res
    LIST=Lists/samples_A1_${SIM_NAME}0_0.txt

    if [[ ! -f "${VCF}" ]]; then
        echo "ERROR: ${VCF} not found"
        continue
    fi

    [[ -s "${LIST}" ]] || bcftools query -l "${VCF}" > "${LIST}"

    if [[ -s ${OUT} ]]; then
        echo "Skipping $(date): A1_${SIM_NAME}0_0 already done"
    elif [[ -n "${SRC}" && -s "${SRC}" ]]; then
        cp "${SRC}" "${OUT}"
        echo "COPIED $(date): ${SIM_NAME} from the true-founder result"
    else
        echo "STARTING $(date): A1_${SIM_NAME}0_0"
        START_TIME=$(date +%s)
        ngsRelate -h "${VCF}" -A AF -T GT -c 1 -O "${OUT}" -p $((THREADS * JOBS))
        end_function "${SIM_NAME} ZERO relatedness" >> "Logs/${TIME}_$(hostname)_timing.log"
    fi

    if [[ -s ${OUT} ]]; then
        echo "COMPLETE $(date): ${SIM_NAME}"
    else
        echo "ERROR: ${SIM_NAME} failed to get relatedness"
    fi
done

end_function "Relatedness (all)"
