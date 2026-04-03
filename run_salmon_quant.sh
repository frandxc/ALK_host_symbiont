#!/bin/bash
set -euo pipefail

IDX="/mnt/e/reanalysis_host_symbiont/03_reference/salmon_index/joint_Amil_Clad"
QUANT_OUT="/mnt/e/reanalysis_host_symbiont/04_quant"
LOG_DIR="/mnt/e/reanalysis_host_symbiont/logs/salmon"
THREADS=8

declare -A SAMPLES
SAMPLES=(
  ["control_1"]="/mnt/f/coral_alk/control"
  ["control_2"]="/mnt/f/coral_alk/control (3)"
  ["control_3"]="/mnt/f/coral_alk/control (4)"
  ["control_4"]="/mnt/f/coral_alk/control (2)"
  ["co2_1"]="/mnt/f/coral_alk/co2"
  ["co2_2"]="/mnt/f/coral_alk/co2_4"
  ["co2_3"]="/mnt/f/coral_alk/co2 (2)"
  ["co2_4"]="/mnt/f/coral_alk/co2 (3)"
  ["alk_naoh_1"]="/mnt/f/coral_alk/alk (3)"
  ["alk_naoh_2"]="/mnt/f/coral_alk/alk (4)"
  ["alk_naoh_3"]="/mnt/f/coral_alk/alk (8)"
  ["alk_naoh_4"]="/mnt/f/coral_alk/alk (7)"
  ["alk_caoh2_1"]="/mnt/f/coral_alk/alk"
  ["alk_caoh2_2"]="/mnt/f/coral_alk/alk (2)"
  ["alk_caoh2_3"]="/mnt/f/coral_alk/alk (6)"
  ["alk_caoh2_4"]="/mnt/f/coral_alk/alk (5)"
  ["co2alk_naoh_1"]="/mnt/f/coral_alk/co2_alk (7)"
  ["co2alk_naoh_2"]="/mnt/f/coral_alk/co2_alk (8)"
  ["co2alk_naoh_3"]="/mnt/f/coral_alk/co2_alk (4)"
  ["co2alk_naoh_4"]="/mnt/f/coral_alk/co2_alk"
  ["co2alk_caoh2_1"]="/mnt/f/coral_alk/co2_alk (5)"
  ["co2alk_caoh2_2"]="/mnt/f/coral_alk/co2_alk (6)"
  ["co2alk_caoh2_3"]="/mnt/f/coral_alk/co2_alk (2)"
  ["co2alk_caoh2_4"]="/mnt/f/coral_alk/co2_alk (3)"
)

echo "开始时间: $(date)" | tee "$LOG_DIR/run_log.txt"

for SAMPLE_ID in "${!SAMPLES[@]}"; do
    DIR="${SAMPLES[$SAMPLE_ID]}"
    R1=$(ls "$DIR"/*_1.fq.gz 2>/dev/null | head -1)
    R2=$(ls "$DIR"/*_2.fq.gz 2>/dev/null | head -1)

    if [ -z "$R1" ] || [ -z "$R2" ]; then
        echo "WARNING: $SAMPLE_ID - FASTQ 文件未找到 in $DIR" | tee -a "$LOG_DIR/run_log.txt"
        continue
    fi

    OUT="$QUANT_OUT/joint/$SAMPLE_ID"
    mkdir -p "$OUT"

    echo "[$SAMPLE_ID] 开始: $(date)" | tee -a "$LOG_DIR/run_log.txt"
    salmon quant \
        -i "$IDX" \
        -l A \
        -1 "$R1" \
        -2 "$R2" \
        -p "$THREADS" \
        -o "$OUT" \
        --validateMappings \
        --gcBias \
        --seqBias \
        --numBootstraps 100 \
        2>> "$LOG_DIR/${SAMPLE_ID}.log"
    echo "[$SAMPLE_ID] 完成: $(date)" | tee -a "$LOG_DIR/run_log.txt"
done

echo "全部完成: $(date)" | tee -a "$LOG_DIR/run_log.txt"
