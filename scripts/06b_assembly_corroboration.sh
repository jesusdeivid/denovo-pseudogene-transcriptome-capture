#!/usr/bin/env bash
set -Eeuo pipefail

SP=${1:?Informe a especie}
THREADS=${2:-25}

OUT="results/06_second_asm/$SP"
CAND="results/04_homology/$SP/${SP}.candidate_tx.fasta"
ASM="$OUT/spades/transcripts.fasta"
RESULT="$OUT/${SP}.candidates_vs_spades.tsv"

mkdir -p "$OUT" logs

# Verificar entradas
[[ -f "$OUT/ASSEMBLY_OK" ]]
[[ -s "$ASM" ]]
[[ -s "$CAND" ]]

echo "ESPECIE: $SP"
echo "INICIO: $(date)"

# 1. Construir banco BLAST

if [[ ! -f "$OUT/BLASTDB_OK" ]]; then

    echo "Construindo banco BLAST"

    makeblastdb \
        -in "$ASM" \
        -dbtype nucl \
        -out "$OUT/${SP}.spades_db" \
        > "logs/06b_makeblastdb_${SP}.log" 2>&1

    touch "$OUT/BLASTDB_OK"

else
    echo "SKIP: banco BLAST concluido"
fi

# 2. Comparar Trinity versus rnaSPAdes

if [[ ! -f "$OUT/MEGABLAST_OK" || ! -f "$RESULT" ]]; then

    echo "Iniciando Megablast"

    blastn \
        -task megablast \
        -query "$CAND" \
        -db "$OUT/${SP}.spades_db" \
        -evalue 1e-50 \
        -perc_identity 99.5 \
        -num_threads "$THREADS" \
        -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qseq sseq' \
        -out "$RESULT.tmp"

    mv "$RESULT.tmp" "$RESULT"

    touch "$OUT/MEGABLAST_OK"

else
    echo "SKIP: Megablast concluido"
fi

echo "Total de alinhamentos:"
wc -l "$RESULT"

echo "Transcritos Trinity com alinhamento:"
cut -f1 "$RESULT" | LC_ALL=C sort -u | wc -l

touch "$OUT/STEP06B_OK"

echo "CONCLUIDO: $(date)"

