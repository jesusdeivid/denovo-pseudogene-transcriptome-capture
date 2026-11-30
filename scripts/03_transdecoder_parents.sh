#!/usr/bin/env bash
set -Eeuo pipefail

SP=${1:?Uso: 03_transdecoder_parents.sh SPECIES ASSEMBLY THREADS}
ASM=${2:?Informe o FASTA Trinity}
THREADS=${3:-16}

PROJ=$(pwd)
ASM=$(readlink -f "$ASM")

OUT="$PROJ/results/03_orfs/$SP"
DB="$PROJ/refs/uniprot_sprot.dmnd"
PFAM="$PROJ/refs/Pfam-A.hmm"

mkdir -p "$OUT" "$PROJ/logs"

echo "[$(date)] Iniciando etapa 3: $SP"

# Verificar dependencias
for prog in TransDecoder.LongOrfs TransDecoder.Predict diamond hmmscan seqkit; do
    command -v "$prog" >/dev/null || {
        echo "ERRO: programa ausente: $prog" >&2
        exit 1
    }
done

for file in "$ASM" "$DB" "$PFAM"; do
    [[ -s "$file" ]] || {
        echo "ERRO: arquivo ausente: $file" >&2
        exit 1
    }
done

cd "$OUT"

# 1. Identificacao de ORFs longas
echo "[$(date)] TransDecoder.LongOrfs"

TD_DIR="$OUT/$(basename "$ASM").transdecoder_dir"

if [[ -s "$TD_DIR/longest_orfs.pep" &&
      -s "$TD_DIR/longest_orfs.cds" ]]; then

    echo "[$(date)] LongOrfs ja concluido; reutilizando resultados"

else

    echo "[$(date)] TransDecoder.LongOrfs"

    TransDecoder.LongOrfs \
        -t "$ASM" \
        -m 100 \
        --output_dir "$OUT" \
        > "$PROJ/logs/td_longorfs_${SP}.log" 2>&1
fi

[[ -s "$TD_DIR/longest_orfs.pep" ]] || {
    echo "ERRO: longest_orfs.pep nao encontrado em $TD_DIR" >&2
    exit 1
}

# 2. Homologia com Swiss-Prot
echo "[$(date)] DIAMOND blastp"

diamond blastp \
    -q "$TD_DIR/longest_orfs.pep" \
    -d "$DB" \
    --max-target-seqs 1 \
    --evalue 1e-5 \
    --ultra-sensitive \
    --threads "$THREADS" \
    --outfmt 6 \
    -o blastp.outfmt6 \
    > "$PROJ/logs/td_blastp_${SP}.log" 2>&1

# 3. Dominios Pfam
echo "[$(date)] HMMER hmmscan"

hmmscan \
    --cpu "$THREADS" \
    --domtblout pfam.domtblout \
    "$PFAM" \
    "$TD_DIR/longest_orfs.pep" \
    > "$PROJ/logs/td_pfam_${SP}.log" 2>&1

# 4. Predicao final de ORFs
echo "[$(date)] TransDecoder.Predict"

TransDecoder.Predict \
    -t "$ASM" \
    --output_dir "$OUT" \
    --retain_pfam_hits pfam.domtblout \
    --retain_blastp_hits blastp.outfmt6 \
    --single_best_only \
    > "$PROJ/logs/td_predict_${SP}.log" 2>&1

# 5. Localizar os arquivos previstos
PEP=$(find "$OUT" -maxdepth 1 -name '*.transdecoder.pep' -print -quit)
CDS=$(find "$OUT" -maxdepth 1 -name '*.transdecoder.cds' -print -quit)

[[ -n "$PEP" && -s "$PEP" ]] || {
    echo "ERRO: arquivo transdecoder.pep ausente" >&2
    exit 1
}

[[ -n "$CDS" && -s "$CDS" ]] || {
    echo "ERRO: arquivo transdecoder.cds ausente" >&2
    exit 1
}

# 6. Extrair ORFs completas
echo "[$(date)] Extraindo ORFs completas"

seqkit grep -nrp 'type:complete' "$PEP" \
    > "${SP}.parents.faa"

grep '^>' "${SP}.parents.faa" \
    | sed 's/^>//; s/ .*//' \
    > "${SP}.parents.ids"

seqkit grep -f "${SP}.parents.ids" "$CDS" \
    > "${SP}.parents.cds"

# 7. Estatisticas
seqkit stats \
    "${SP}.parents.faa" \
    "${SP}.parents.cds" \
    > "${SP}.parents.stats.tsv"

touch STEP03_OK

echo "[$(date)] Etapa 3 concluida: $SP"
