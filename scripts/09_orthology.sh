#!/usr/bin/env bash
# =============================================================================
# 08_orthology.sh THREADS
# Ortologia entre as seis especies usando APENAS os proteomas intactos
# (parentais). Os pseudogenes entram depois, pendurados no ortogrupo do seu
# parental - nunca na inferencia de ortologia, porque sequencias degeneradas
# distorcem as arvores de genes.
# =============================================================================
set -Eeuo pipefail
THREADS=${1:-16}
OUT=results/08_orthology
mkdir -p "$OUT/proteomes" logs
for SP in $(python -c "import yaml;print(' '.join(yaml.safe_load(open('config/config.yaml'))['species']))"); do
  cp "results/03_orfs/$SP/${SP}.parents.faa" "$OUT/proteomes/${SP}.faa"
done
cp refs/outgroup_proteome.fasta "$OUT/proteomes/outgroup.faa"

orthofinder -f "$OUT/proteomes" -t "$THREADS" -a 4 -M msa -S diamond \
  -o "$OUT/of_run" > "logs/orthofinder.log" 2>&1
