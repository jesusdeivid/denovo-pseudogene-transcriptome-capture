#!/usr/bin/env bash
# =============================================================================
# 01_qc_reads.sh SPECIES SAMPLE FQ1 FQ2 THREADS
# Limpeza + correcao de erros. A correcao de erros e CRITICA aqui: cada erro de
# sequenciamento nao corrigido que cai num codon de sentido pode virar um "stop
# prematuro" falso na montagem.
# =============================================================================
set -Eeuo pipefail
SP=$1; SM=$2; FQ1=$3; FQ2=$4; THREADS=${5:-16}
OUT=results/01_reads/$SP/$SM
mkdir -p "$OUT" logs

# 1) remocao de adaptadores + corte por qualidade (janela deslizante 3'->5')
fastp -i "$FQ1" -I "$FQ2" \
      -o "$OUT/${SM}_R1.clean.fq.gz" -O "$OUT/${SM}_R2.clean.fq.gz" \
      --detect_adapter_for_pe \
      --qualified_quality_phred 20 --unqualified_percent_limit 30 \
      --cut_right --cut_right_window_size 4 --cut_right_mean_quality 20 \
      --length_required 50 --n_base_limit 5 \
      --thread "$THREADS" \
      --json "$OUT/${SM}.fastp.json" --html "$OUT/${SM}.fastp.html" \
      2> "logs/fastp_${SM}.log"

# 2) correcao de erros baseada em k-mers (Rcorrector). As reads corrigidas
#    servem para (re)montagem; a VALIDACAO das disrupcoes usa as reads
#    apenas aparadas (nao corrigidas), para nao mascarar a evidencia.
run_rcorrector.pl -1 "$OUT/${SM}_R1.clean.fq.gz" -2 "$OUT/${SM}_R2.clean.fq.gz" \
                  -t "$THREADS" -od "$OUT" 2> "logs/rcorrector_${SM}.log"

# 3) descartar pares marcados como "unfixable"
python scripts/filter_unfixable_pe.py \
  -1 "$OUT/${SM}_R1.clean.cor.fq.gz" -2 "$OUT/${SM}_R2.clean.cor.fq.gz" \
  -o "$OUT" -s "$SM"

fastqc -t "$THREADS" -o "$OUT" "$OUT/${SM}_R1.final.fq.gz" "$OUT/${SM}_R2.final.fq.gz"
