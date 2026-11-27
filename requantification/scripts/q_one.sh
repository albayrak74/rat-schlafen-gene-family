#!/bin/bash
# usage: q_one.sh OUTDIR MAXSPOTS MODE RUN...   (MODE: se | mate1)
cd /home/claude/g7/rnaseq
OUT=$1; N=$2; MODE=$3; shift 3
[ -f $OUT/quant.sf ] && exit 0
( for R in "$@"; do
    F=work/$R.sra
    curl -s -f -o $F https://sra-pub-run-odp.s3.amazonaws.com/sra/$R/$R || { echo "$R dl_fail" >> run2.log; continue; }
    if [ $MODE = mate1 ]; then fastq-dump -X $N --split-spot --skip-technical --stdout $F 2>/dev/null | awk 'NR%8>=1 && NR%8<=4'
    else fastq-dump -X $N --stdout $F 2>/dev/null; fi
    rm -f $F
  done ) | salmon quant -i ref/salmon_idx -l A -r /dev/stdin -p 2 --validateMappings -o $OUT >/dev/null 2>&1
echo "$OUT $(date +%H:%M) $(grep -o '"percent_mapped": [0-9.]*\|"num_processed": [0-9]*' $OUT/aux_info/meta_info.json | tr '\n' ' ')" >> run2.log
