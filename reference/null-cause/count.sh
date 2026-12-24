#!/bin/bash
# Usage: bash reference/null-cause/count.sh STAR_INDEX BINS.gff READS.fq.gz OUT_PREFIX
#
# One sample of R or C (README.md): STAR alignment keeping uniquely aligned reads, then the
# counts of dexseq_count.py (OUT_PREFIX.counts.txt). coverage.sh adds the base coverage later.
# DEXSEQ_COUNT names dexseq_count.py and HTSEQ_PYTHON a Python with HTSeq 2.1.2.
set -euo pipefail
index=$1 gff=$2 reads=$3 out=$4
STAR --runThreadN 4 --genomeDir "$index" --readFilesIn "$reads" --readFilesCommand zcat \
  --outFilterMultimapNmax 1 --outSAMtype BAM SortedByCoordinate --outSAMattributes NH \
  --limitBAMsortRAM 4000000000 --outFileNamePrefix "$out." > /dev/null
mv "$out.Aligned.sortedByCoord.out.bam" "$out.bam"
samtools index "$out.bam"
"$HTSEQ_PYTHON" "$DEXSEQ_COUNT" -f bam -r pos -p no -s no "$gff" "$out.bam" "$out.counts.txt"
