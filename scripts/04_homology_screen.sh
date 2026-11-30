#!/usr/bin/env bash
# 04_homology_screen.sh SPECIES ASSEMBLY THREADS EXONERATE_JOBS
set -Eeuo pipefail
SP=${1:?Informe especie}; ASM=${2:?Informe FASTA}; THREADS=${3:-16}; JOBS=${4:-20}
PROJ=$(pwd); ASM=$(readlink -f "$ASM")
OUT="$PROJ/results/04_homology/$SP"; DIS="$PROJ/results/09_disruptions"
mkdir -p "$OUT" "$DIS" "$PROJ/logs"
for x in diamond seqkit makeblastdb tblastn exonerate python3; do command -v "$x" >/dev/null || { echo "Ausente: $x" >&2; exit 1; }; done
python3 -c 'import yaml, pyfaidx' || { echo 'Instale pyyaml e pyfaidx no Python ativo' >&2; exit 1; }
for x in "$ASM" "$PROJ/refs/uniprot_sprot.fasta" "$PROJ/refs/outgroup_proteome.fasta"; do [[ -s "$x" ]] || { echo "Ausente: $x" >&2; exit 1; }; done
[[ -s "$PROJ/scripts/detect_disruptions.py" ]] || { echo 'Falta detect_disruptions.py' >&2; exit 1; }
[[ -s "$PROJ/scripts/04_prepare_pairs.py" && -s "$PROJ/scripts/04_exonerate_pairs.py" ]] || { echo 'Faltam scripts auxiliares' >&2; exit 1; }
cd "$OUT"
echo "[$(date)] Iniciando $SP"
# Rebuild db only if not previously finished. Do not concatenate all inputs repeatedly.
if [[ ! -f DB_OK ]]; then
  rm -f DB_OK
  inputs=("$PROJ/refs/uniprot_sprot.fasta" "$PROJ/refs/outgroup_proteome.fasta")
  for file in "$PROJ"/results/03_orfs/*/*.parents.faa; do
    [[ -s "$file" ]] || continue
    [[ "$(basename "$(dirname "$file")")" == "$SP" ]] && continue
    inputs+=("$file")
  done
  [[ ${#inputs[@]} -ge 7 ]] || { echo 'Proteomas de outras especies ausentes' >&2; exit 1; }
  cat "${inputs[@]}" > parents_db.faa.tmp
  mv parents_db.faa.tmp parents_db.faa
  # Exact duplicates are collapsed. Original IDs remain in parents_db.faa.
  seqkit rmdup -s -o parents_db.nr.faa.tmp parents_db.faa > "$PROJ/logs/04_rmdup_${SP}.log" 2>&1
  mv parents_db.nr.faa.tmp parents_db.nr.faa
  diamond makedb --in parents_db.nr.faa -d parents_db --threads "$THREADS" > "$PROJ/logs/04_makedb_${SP}.log" 2>&1
  touch DB_OK
fi
if [[ ! -f DIAMOND_OK ]]; then
  rm -f DIAMOND_OK
  diamond blastx -q "$ASM" -d parents_db --threads "$THREADS" \
    --evalue 1e-10 --max-target-seqs 25 --ultra-sensitive --frameshift 15 \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen \
    -o "${SP}.diamond_blastx.tsv.tmp" > "$PROJ/logs/04_diamond_${SP}.log" 2>&1
  mv "${SP}.diamond_blastx.tsv.tmp" "${SP}.diamond_blastx.tsv"
  touch DIAMOND_OK
fi
if [[ ! -f FILTER_OK ]]; then
  rm -f FILTER_OK
  awk -F '\t' '$4>=80 {print $1}' "${SP}.diamond_blastx.tsv" | sort -u > "${SP}.candidate_tx.ids"
  awk -F '\t' '$4>=80 {print $2}' "${SP}.diamond_blastx.tsv" | sort -u > "${SP}.parents_hit.ids"
  [[ -s "${SP}.candidate_tx.ids" && -s "${SP}.parents_hit.ids" ]] || { echo 'Nenhum candidato no filtro inicial' >&2; exit 1; }
  seqkit grep -f "${SP}.candidate_tx.ids" "$ASM" > "${SP}.candidate_tx.fasta.tmp"
  mv "${SP}.candidate_tx.fasta.tmp" "${SP}.candidate_tx.fasta"
  seqkit grep -f "${SP}.parents_hit.ids" parents_db.nr.faa > "${SP}.parents_hit.faa.tmp"
  mv "${SP}.parents_hit.faa.tmp" "${SP}.parents_hit.faa"
  [[ -s "${SP}.candidate_tx.fasta" && -s "${SP}.parents_hit.faa" ]] || exit 1
  touch FILTER_OK
fi
if [[ ! -f TBLASTN_OK ]]; then
  rm -f TBLASTN_OK
  makeblastdb -in "${SP}.candidate_tx.fasta" -dbtype nucl -out "${SP}.txdb" > "$PROJ/logs/04_makeblastdb_${SP}.log" 2>&1
  tblastn -query "${SP}.parents_hit.faa" -db "${SP}.txdb" \
    -evalue 1e-10 -seg no -comp_based_stats 2 -max_target_seqs 50 -num_threads "$THREADS" \
    -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen sframe qseq sseq' \
    -out "${SP}.tblastn.tsv.tmp" 2> "$PROJ/logs/04_tblastn_${SP}.log"
  mv "${SP}.tblastn.tsv.tmp" "${SP}.tblastn.tsv"
  [[ -s "${SP}.tblastn.tsv" ]] || { echo 'tblastn sem hits' >&2; exit 1; }
  touch TBLASTN_OK
fi
if [[ ! -f PAIRS_OK ]]; then
  rm -f PAIRS_OK
  python3 "$PROJ/scripts/04_prepare_pairs.py" \
    --tblastn "${SP}.tblastn.tsv" --output "${SP}.exonerate_pairs.tsv" \
    --max-parents-per-tx "${MAX_PARENTS_PER_TX:-3}" --min-aa 80
  [[ $(wc -l < "${SP}.exonerate_pairs.tsv") -gt 1 ]] || { echo 'Sem pares para Exonerate' >&2; exit 1; }
  touch PAIRS_OK
fi
if [[ ! -f EXONERATE_OK ]]; then
  rm -f EXONERATE_OK
  python3 "$PROJ/scripts/04_exonerate_pairs.py" \
    --pairs "${SP}.exonerate_pairs.tsv" \
    --proteins "${SP}.parents_hit.faa" \
    --transcripts "${SP}.candidate_tx.fasta" \
    --outdir "$OUT/exonerate_pairs" --jobs "$JOBS" \
    > "$PROJ/logs/04_exonerate_${SP}.log" 2>&1
  [[ -f exonerate.vulgar ]] || exit 1
  touch EXONERATE_OK
fi
if [[ ! -f DISRUPTIONS_OK ]]; then
  rm -f DISRUPTIONS_OK
  python3 "$PROJ/scripts/detect_disruptions.py" \
    --tblastn "${SP}.tblastn.tsv" --fasta "${SP}.candidate_tx.fasta" \
    --species "$SP" --config "$PROJ/config/config.yaml" \
    --prefix "$DIS/$SP" > "$PROJ/logs/04_disruptions_${SP}.log" 2>&1
  [[ -s "$DIS/$SP.hits.tsv" && -s "$DIS/$SP.disruptions.tsv" ]] || exit 1
  touch DISRUPTIONS_OK
fi
printf 'candidate_transcripts\t%s\nselected_parents\t%s\nexonerate_pairs\t%s\n' \
 "$(wc -l < "${SP}.candidate_tx.ids")" "$(wc -l < "${SP}.parents_hit.ids")" "$(( $(wc -l < "${SP}.exonerate_pairs.tsv") - 1 ))" > summary.tsv
touch STEP04_OK
echo "[$(date)] Etapa 4 concluida: $SP"
