#!/usr/bin/env bash
set -Eeuo pipefail

SP=${1:?Informe a especie}
THREADS=${2:-20}

ASM=$(python3 - "$SP" <<'PY'
import yaml, sys
with open("config/config.yaml") as f:
    print(yaml.safe_load(f)["assemblies"][sys.argv[1]])
PY
)

OUT="results/05_reads_evidence/$SP"
mkdir -p "$OUT" logs

[[ -s "$ASM" ]] || {
    echo "ERRO: assembly ausente: $ASM"
    exit 1
}

for prog in bowtie2 bowtie2-build samtools salmon python3; do
    command -v "$prog" >/dev/null
done

mapfile -t SAMPLES < <(
    awk -F'\t' -v sp="$SP" \
        'NR>1 && $1==sp {print $2}' config/samples.tsv
)

if [[ ${#SAMPLES[@]} -eq 0 ]]; then
    echo "ERRO: nenhuma biblioteca encontrada para $SP"
    exit 1
fi

BOOTSTRAPS=$(python3 -c \
'import yaml; print(yaml.safe_load(open("config/config.yaml"))["expression"]["bootstraps"])')

echo "ESPECIE: $SP"
echo "THREADS: $THREADS"
echo "ASSEMBLY: $ASM"
echo "BIBLIOTECAS: ${#SAMPLES[@]}"
echo "INICIO: $(date)"

# 1. Indice Bowtie2

if [[ ! -f "$OUT/BOWTIE_INDEX_OK" ]]; then

    bowtie2-build \
        --threads "$THREADS" \
        "$ASM" "$OUT/${SP}.bt2" \
        > "logs/05_bt2_index_${SP}.log" 2>&1

    touch "$OUT/BOWTIE_INDEX_OK"
fi

# 2. Indice Salmon

if [[ ! -f "$OUT/SALMON_INDEX_OK" ]]; then

    salmon index \
        -t "$ASM" \
        -i "$OUT/${SP}.salmon_idx" \
        -k 31 \
        -p "$THREADS" \
        --keepDuplicates \
        > "logs/05_salmon_index_${SP}.log" 2>&1

    touch "$OUT/SALMON_INDEX_OK"
fi

# 3. Processamento por biblioteca

for SM in "${SAMPLES[@]}"; do

    R1="results/01_reads/$SP/$SM/${SM}_R1.clean.fq.gz"
    R2="results/01_reads/$SP/$SM/${SM}_R2.clean.fq.gz"

    [[ -s "$R1" && -s "$R2" ]] || {
        echo "ERRO: reads ausentes para $SM"
        exit 1
    }

    echo "BIBLIOTECA: $SM"

    # A. Mapeamento Bowtie2

    if [[ ! -f "$OUT/${SM}.MAPPING_OK" ]]; then

        bowtie2 \
            -x "$OUT/${SP}.bt2" \
            -1 "$R1" -2 "$R2" \
            -p "$THREADS" \
            --sensitive \
            --no-mixed \
            --no-discordant \
            --no-unal \
            -X 800 \
            2> "logs/bt2_${SM}.log" \
        | samtools sort \
            -@ 4 -m 1G \
            -o "$OUT/${SM}.bam" -

        samtools quickcheck -v "$OUT/${SM}.bam"
        samtools index "$OUT/${SM}.bam"

        samtools view \
            -b -F 0x904 -q 1 \
            "$OUT/${SM}.bam" \
            > "$OUT/${SM}.primary.bam"

        samtools quickcheck -v "$OUT/${SM}.primary.bam"
        samtools index "$OUT/${SM}.primary.bam"

        samtools flagstat "$OUT/${SM}.bam" \
            > "$OUT/${SM}.flagstat"

        samtools flagstat "$OUT/${SM}.primary.bam" \
            > "$OUT/${SM}.primary.flagstat"

        touch "$OUT/${SM}.MAPPING_OK"
    fi

    # B. Quantificacao Salmon

    if [[ ! -f "$OUT/${SM}.SALMON_OK" ]]; then

        salmon quant \
            -i "$OUT/${SP}.salmon_idx" \
            -l A \
            -1 "$R1" -2 "$R2" \
            -p "$THREADS" \
            --validateMappings \
            --seqBias --gcBias \
            --numBootstraps "$BOOTSTRAPS" \
            --dumpEq \
            -o "$OUT/${SM}.salmon" \
            > "logs/salmon_${SM}.log" 2>&1

        [[ -s "$OUT/${SM}.salmon/quant.sf" ]]
        [[ -s "$OUT/${SM}.salmon/aux_info/bootstrap/bootstraps.gz" ]]

        touch "$OUT/${SM}.SALMON_OK"
    fi

    echo "BIBLIOTECA CONCLUIDA: $SM"

done

touch "$OUT/MAP_QUANT_OK"

echo "PROCESSAMENTO CONCLUIDO: $(date)"

