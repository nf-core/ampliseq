#!/bin/bash

# Usage: taxref_reformat_dada2_genus.sh <number of ranks to keep> <assignTaxonomy fasta, optionally gzipped>
#
# Cuts assignTaxonomy() headers after the given rank, normally the genus, and ends each with a
# semicolon. Shorter headers keep their ranks.
set -euo pipefail

n="$1"
f="$2"
cut_headers() {
    awk -v n="$n" '/^>/ { sub(/;+$/, ""); if (split($0, r, ";") > n) { $0 = r[1]; for (i = 2; i <= n; i++) $0 = $0 ";" r[i] } print $0 ";"; next } { print }'
}
case "$f" in
    *.gz) gunzip -c "$f" | cut_headers | gzip -c > "$f.tmp" ;;
    *) cut_headers < "$f" > "$f.tmp" ;;
esac
mv "$f.tmp" "$f"
