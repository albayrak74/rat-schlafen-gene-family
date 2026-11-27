#!/bin/bash
cd /home/claude/g7/rnaseq
tail -n +2 subset88.tsv | cut -f1 | while read R; do
  if [ -f quant/$R/quant.sf ]; then continue; fi
  F=/home/claude/g7/rnaseq/work/$R.sra
  curl -s -f -o $F https://sra-pub-run-odp.s3.amazonaws.com/sra/$R/$R || { echo "$R dl_fail" >> run.log; continue; }
  fastq-dump -X 5000000 --stdout $F 2>/dev/null | salmon quant -i ref/salmon_idx -l A -r /dev/stdin -p 2 --validateMappings -o quant/$R >/dev/null 2>&1
  rm -f $F
  echo "$R $(date +%H:%M) $(grep -o '"percent_mapped": [0-9.]*' quant/$R/aux_info/meta_info.json)" >> run.log
done
echo DONE >> run.log
