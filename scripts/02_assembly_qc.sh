
#!/usr/bin/env bash
set -Eeuo pipefail

# Dependencias do BUSCO
export PATH="/home/guerra_alunos/miniconda3/envs/exonerate/bin:$PATH"

SP=${1:?Informe a especie}
ASM=${2:?Informe a montagem Trinity}
THREADS=${3:-12}

OUT="results/02_asmqc/$SP"
mkdir -p "$OUT" logs

TRINITY_STATS="/home/guerra_alunos/miniconda3/envs/exonerate/opt/trinity-2.8.5/util/TrinityStats.pl"
BUSCO_LINEAGE="refs/busco_downloads/lineages/eukaryota_odb10"
UNIVEC_DB="refs/UniVec_Core/UniVec_Core"

echo "[$(date)] Iniciando ou retomando QC: $SP"

# Verificar dependencias
for PROG in seqkit busco metaeuk blastn blastdbcmd; do
    if ! command -v "$PROG" >/dev/null 2>&1; then
        echo "ERRO: programa ausente: $PROG" >&2
        exit 1
    fi
done

for FILE in "$ASM" "$TRINITY_STATS"; do
    if [[ ! -s "$FILE" ]]; then
        echo "ERRO: arquivo ausente ou vazio: $FILE" >&2
        exit 1
    fi
done

if [[ ! -d "$BUSCO_LINEAGE" ]]; then
    echo "ERRO: linhagem BUSCO ausente" >&2
    exit 1
fi

blastdbcmd -db "$UNIVEC_DB" -info >/dev/null

# 1. Estatisticas gerais
SEQKIT_OUT="$OUT/${SP}.seqkit.tsv"

if [[ -s "$SEQKIT_OUT" ]]; then
    echo "[$(date)] seqkit ja concluido; reutilizando"
else
    echo "[$(date)] Executando seqkit"
    seqkit stats -a "$ASM" > "$SEQKIT_OUT"
fi

# 2. Estatisticas Trinity
TRINITY_OUT="$OUT/${SP}.trinity_stats.txt"

if [[ -s "$TRINITY_OUT" ]]; then
    echo "[$(date)] TrinityStats ja concluido; reutilizando"
else
    echo "[$(date)] Executando TrinityStats"
    perl "$TRINITY_STATS" "$ASM" > "$TRINITY_OUT"
fi

# 3. BUSCO
BUSCO_DIR="$OUT/${SP}_busco"

# BUSCO v5 normalmente gera o resumo na raiz do diretorio.
BUSCO_SUMMARY=$(find "$BUSCO_DIR" -maxdepth 1 \
    -type f -name 'short_summary*.txt' \
    -size +0c -print -quit 2>/dev/null || true)

if [[ -n "$BUSCO_SUMMARY" ]] &&
   grep -q 'Complete BUSCOs' "$BUSCO_SUMMARY"; then

    echo "[$(date)] BUSCO ja concluido; reutilizando"

else

    echo "[$(date)] BUSCO ainda nao concluido"

    # Preservar tentativas anteriores, se existirem.
    if [[ -d "$BUSCO_DIR" ]]; then
        BACKUP="${BUSCO_DIR}.incomplete.$(date +%Y%m%d_%H%M%S)"
        mv "$BUSCO_DIR" "$BACKUP"
        echo "[$(date)] Tentativa anterior preservada: $BACKUP"
    fi

    echo "[$(date)] Executando BUSCO"

    busco \
        -i "$ASM" \
        -m transcriptome \
        -l "$BUSCO_LINEAGE" \
        -o "${SP}_busco" \
        --out_path "$OUT" \
        -c "$THREADS" \
        --offline \
        > "logs/busco_${SP}.log" 2>&1

    BUSCO_SUMMARY=$(find "$BUSCO_DIR" -maxdepth 1 \
        -type f -name 'short_summary*.txt' \
        -size +0c -print -quit)

    if [[ -z "$BUSCO_SUMMARY" ]] ||
       ! grep -q 'Complete BUSCOs' "$BUSCO_SUMMARY"; then
        echo "ERRO: BUSCO terminou sem resumo valido" >&2
        exit 1
    fi

    echo "[$(date)] BUSCO concluido: $SP"
fi

# 4. Triagem UniVec
UNIVEC_OUT="$OUT/${SP}.univec.tsv"
UNIVEC_OK="$OUT/${SP}.univec_complete.ok"

if [[ -f "$UNIVEC_OK" ]]; then
    echo "[$(date)] UniVec ja concluido; reutilizando"
else
    echo "[$(date)] Executando BLASTN UniVec"

    # Arquivo temporario evita tratar saida parcial como concluida.
    UNIVEC_TMP="${UNIVEC_OUT}.tmp"
    rm -f "$UNIVEC_TMP"

    blastn \
        -task blastn \
        -query "$ASM" \
        -db "$UNIVEC_DB" \
        -reward 1 \
        -penalty -5 \
        -gapopen 3 \
        -gapextend 3 \
        -dust yes \
        -evalue 700 \
        -searchsp 1750000000000 \
        -num_threads "$THREADS" \
        -outfmt '6 qseqid sseqid pident length qstart qend evalue' \
        > "$UNIVEC_TMP"

    mv "$UNIVEC_TMP" "$UNIVEC_OUT"

    cut -f1 "$UNIVEC_OUT" | sort -u \
        > "$OUT/${SP}.vector_hits.ids"

    touch "$UNIVEC_OK"

    echo "[$(date)] UniVec concluido: $SP"
fi

echo "[$(date)] Etapa 02 concluida para $SP"

