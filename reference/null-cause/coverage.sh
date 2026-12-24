#!/bin/bash
# Usage: bash reference/null-cause/coverage.sh CHOSEN.bed SAMPLE.bam OUT.coverage.txt
#
# Base coverage of each chosen bin, as recount2 adds it up: aligned bases only (no deletions
# or splice gaps), reads with a mapping quality of at least 10. tables.py writes CHOSEN.bed.
set -euo pipefail
samtools bedcov -j -Q 10 "$1" "$2" > "$3.tmp"
mv "$3.tmp" "$3"
