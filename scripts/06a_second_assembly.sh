#!/usr/bin/env bash
set -Eeuo pipefail

SP=${1:?Informe a especie}
THREADS=${2:-25}
MEM=${3:-250}

OUT="results/06_second_asm/$SP"
mkdir -p "$OUT" logs

# Verificar checkpoint
if [[ -f "$OUT/ASSEMBLY_OK" && -s "$OUT/spades/transcripts.fasta" ]]; then
    echo "Montagem de $SP ja concluida."
    exit 0
fi

# Identificar bibliotecas
mapfile -t R1 < <(
    awk -F'\t' -v sp="$SP" \
    'NR>1 && $1==sp {
        print "results/01_reads/"$1"/"$2"/"$2"_R1.final.fq.gz"
    }' config/samples.tsv
)

mapfile -t R2 < <(
    awk -F'\t' -v sp="$SP" \
    'NR>1 && $1==sp {
        print "results/01_reads/"$1"/"$2"/"$2"_R2.final.fq.gz"
    }' config/samples.tsv
)

# Validar entradas
if [[ ${#R1[@]} -eq 0 || ${#R1[@]} -ne ${#R2[@]} ]]; then
    echo "ERRO: bibliotecas ausentes ou inconsistentes."
    exit 1
fi

for FILE in "${R1[@]}" "${R2[@]}"; do
    if [[ ! -s "$FILE" ]]; then
        echo "ERRO: arquivo ausente ou vazio: $FILE"
        exit 1
    fi
done

echo "Especie: $SP"
echo "Bibliotecas: ${#R1[@]}"
echo "Threads: $THREADS"
echo "Memoria: $MEM GB"

# Preparar reads
if [[ ! -f "$OUT/READS_OK" ]]; then

    if [[ ${#R1[@]} -eq 1 ]]; then
        ln -sfn "$(realpath "${R1[0]}")" "$OUT/all_R1.fq.gz"
        ln -sfn "$(realpath "${R2[0]}")" "$OUT/all_R2.fq.gz"
    else
        cat "${R1[@]}" > "$OUT/all_R1.fq.gz"
        cat "${R2[@]}" > "$OUT/all_R2.fq.gz"
    fi

    touch "$OUT/READS_OK"
fi

# Montagem independente
echo "Iniciando rnaSPAdes: $(date)"

rnaspades.py \
    -1 "$OUT/all_R1.fq.gz" \
    -2 "$OUT/all_R2.fq.gz" \
    -t "$THREADS" \
    -m "$MEM" \
    -o "$OUT/spades" \
    > "logs/spades_${SP}.log" 2>&1

# Validar montagem
if [[ ! -s "$OUT/spades/transcripts.fasta" ]]; then
    echo "ERRO: montagem nao encontrada."
    exit 1
fi

touch "$OUT/ASSEMBLY_OK"

echo "Montagem concluida: $(date)"
seqkit stats "$OUT/spades/transcripts.fasta"
