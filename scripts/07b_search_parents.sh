#!/usr/bin/env bash
set -Eeuo pipefail

SP=${1:?Informe a especie}
THREADS=${2:-25}

OUT="results/07_dnds/$SP"
QUERY="$OUT/${SP}.candidates.fasta"
PARENTS="results/03_orfs/$SP/${SP}.parents.cds"

mkdir -p "$OUT/db" logs

[[ -f "$OUT/SELECT_OK" ]] || exit 1
[[ -s "$QUERY" ]] || exit 1
[[ -s "$PARENTS" ]] || exit 1

DB="$OUT/db/${SP}.parents"

if [[ ! -f "$OUT/PARENT_DB_OK" ]]; then

    makeblastdb \
        -in "$PARENTS" \
        -dbtype nucl \
        -parse_seqids \
        -out "$DB"

    touch "$OUT/PARENT_DB_OK"
fi

if [[ ! -f "$OUT/PARENT_BLAST_OK" ]]; then

    blastn \
        -task blastn \
        -query "$QUERY" \
        -db "$DB" \
        -evalue 1e-10 \
        -word_size 11 \
        -perc_identity 65 \
        -dust yes \
        -max_target_seqs 100 \
        -num_threads "$THREADS" \
        -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend qlen slen bitscore sstart send evalue sstrand' \
        -out "$OUT/${SP}.cand_vs_parents.blastn.tsv.tmp"

    mv "$OUT/${SP}.cand_vs_parents.blastn.tsv.tmp" \
       "$OUT/${SP}.cand_vs_parents.blastn.tsv"

    touch "$OUT/PARENT_BLAST_OK"
fi

echo "CONCLUIDO: $SP"
echo "Registros BLASTn:"
wc -l "$OUT/${SP}.cand_vs_parents.blastn.tsv"

