#!/usr/bin/env bash
# STARsolo on one demultiplexed Flex sample, aligning the 50 bp probe insert (R2) to the probe-set reference.
# usage: run_starsolo.sh <index_dir> <fastq_prefix> <out_dir> <cb_whitelist> <threads>
set -euo pipefail
idx=$1; prefix=$2; out=$3; wl=$4; threads=${5:-8}
mkdir -p "$out"
STAR --runThreadN "$threads" \
  --genomeDir "$idx" \
  --readFilesIn "${prefix}_S1_L001_R2_001.fastq.gz" "${prefix}_S1_L001_R1_001.fastq.gz" \
  --readFilesCommand gzip -cd \
  --soloType CB_UMI_Simple \
  --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 12 \
  --soloBarcodeReadLength 0 \
  --soloCBwhitelist "$wl" \
  --soloStrand Forward \
  --soloFeatures Gene \
  --soloUMIdedup 1MM_CR \
  --soloCellFilter EmptyDrops_CR \
  --soloCellReadStats Standard \
  --alignIntronMax 1 \
  --outFilterMismatchNmax 3 \
  --outFilterScoreMinOverLread 0.8 --outFilterMatchNminOverLread 0.8 \
  --outSAMtype None \
  --outFileNamePrefix "$out/"
