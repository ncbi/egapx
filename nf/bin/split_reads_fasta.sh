#!/usr/bin/env bash
# Split read FASTA files into gzipped parts for parallel alignment.
#   split_reads_fasta.sh SPLIT_MIN SPLIT_IDS OUTDIR FILE...
# Parts = max(reads / SPLIT_IDS, SPLIT_MIN); SPLIT_MIN = 0 disables splitting.
# Each source file is deleted right after it is split to free space; unsplit
# files are moved into OUTDIR.
# Writes ./stats (seqkit stats) and ./numbers (count, min, ids, derived, used).
set -euo pipefail

split_min=$1
split_ids=$2
outdir=$3
shift 3

seqkit stats "$@" > ./stats
id_count=$(awk '
    NR == 1 { next }
    {
        count = $4
        gsub(/,/, "", count)
        if (count !~ /^[0-9]+$/) {
            print "Invalid sequence count in seqkit stats: " $0 > "/dev/stderr"
            failed = 1
            exit 1
        }
        if (rows && count != first_count) {
            print "FASTA files have different sequence counts; cannot split paired reads consistently" > "/dev/stderr"
            failed = 1
            exit 1
        }
        first_count = count
        rows++
    }
    END {
        if (failed) exit 1
        if (!rows) {
            print "No FASTA sequence counts found in seqkit stats" > "/dev/stderr"
            exit 1
        }
        print first_count
    }
' ./stats)
id_split_num=$(( id_count / split_ids ))
if [[ $split_min -gt 0 ]]; then
    split_to_use=$(( id_split_num > split_min ? id_split_num : split_min ))
else
    split_to_use=1
fi
printf '%s\n' "$id_count" "$split_min" "$split_ids" "$id_split_num" "$split_to_use" > ./numbers

mkdir -p "$outdir"
for f in "$@"; do
    if [[ $split_to_use -gt 1 ]]; then
        seqkit split2 -p "$split_to_use" -O "$outdir" --extension .gz "$f"
        rm -f "$f"
    elif [[ ! "$f" -ef "$outdir/$(basename "$f")" ]]; then
        mv "$f" "$outdir/"
    fi
done
