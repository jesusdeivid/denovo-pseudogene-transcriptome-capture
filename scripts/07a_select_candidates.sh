
#!/usr/bin/env bash
set -Eeuo pipefail

SP=${1:?Informe a especie}

OUT="results/07_dnds/$SP"

VAL="results/09_disruptions/${SP}.readback.tsv"
EXP="results/09_disruptions/${SP}.expression.tsv"
ASM="results/04_homology/$SP/${SP}.candidate_tx.fasta"

mkdir -p "$OUT"

for F in "$VAL" "$EXP" "$ASM"; do
    [[ -s "$F" ]] || {
        echo "Arquivo ausente: $F" >&2
        exit 1
    }
done

# Transcritos com disrupcoes sustentadas
awk -F'\t' 'NR>1 && $16==1 {print $2}' "$VAL" \
    | LC_ALL=C sort -u \
    > "$OUT/${SP}.readback_pass.ids"

# Transcritos com evidencia de expressao
awk -F'\t' 'NR>1 && $10>=1 {print $1}' "$EXP" \
    | LC_ALL=C sort -u \
    > "$OUT/${SP}.expression_pass.ids"

# Intersecao
LC_ALL=C comm -12 \
    "$OUT/${SP}.readback_pass.ids" \
    "$OUT/${SP}.expression_pass.ids" \
    > "$OUT/${SP}.candidates.ids"

# Extrair sequencias candidatas
seqkit grep \
    -f "$OUT/${SP}.candidates.ids" \
    "$ASM" \
    > "$OUT/${SP}.candidates.fasta"

# Preservar apenas eventos sustentados pelas reads
awk -F'\t' '
    NR==FNR {keep[$1]=1; next}
    FNR==1 || ($2 in keep && $16==1)
' "$OUT/${SP}.candidates.ids" "$VAL" \
    > "$OUT/${SP}.validated_sites.tsv"

EXPECTED=$(wc -l < "$OUT/${SP}.candidates.ids")
OBSERVED=$(grep -c '^>' "$OUT/${SP}.candidates.fasta")

echo "Especie: $SP"
echo "Candidatos esperados: $EXPECTED"
echo "Sequencias extraidas: $OBSERVED"

[[ "$EXPECTED" -eq "$OBSERVED" ]] || exit 1

touch "$OUT/SELECT_OK"

