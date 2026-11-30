#!/usr/bin/env python3
"""Select top protein/transcript pairs from tblastn for pairwise exonerate."""
import argparse, collections, csv, pathlib
p=argparse.ArgumentParser()
p.add_argument('--tblastn',required=True)
p.add_argument('--output',required=True)
p.add_argument('--max-parents-per-tx',type=int,default=3)
p.add_argument('--min-aa',type=int,default=80)
a=p.parse_args()
# Columns: qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen sframe qseq sseq
by_pair=collections.defaultdict(list)
with open(a.tblastn) as fh:
 for line in fh:
  if not line.strip() or line.startswith('#'): continue
  f=line.rstrip('\n').split('\t')
  if len(f)!=17: raise SystemExit(f'Expected 17 columns, found {len(f)}')
  by_pair[(f[1],f[0])].append(f)
by_tx=collections.defaultdict(list)
for (tx,parent), hs in by_pair.items():
 covered=set()
 for h in hs:
  covered.update(range(int(h[6]),int(h[7])+1))
 if len(covered)<a.min_aa: continue
 bits=sum(float(h[11]) for h in hs)
 best=min(float(h[10]) for h in hs)
 by_tx[tx].append((parent,bits,best,len(covered)))
pathlib.Path(a.output).parent.mkdir(parents=True,exist_ok=True)
with open(a.output,'w') as out:
 w=csv.writer(out,delimiter='\t',lineterminator='\n')
 w.writerow(['transcript','parent','sum_bitscore','best_evalue','aligned_aa'])
 for tx in sorted(by_tx):
  ranked=sorted(by_tx[tx],key=lambda x:(-x[1],x[2],x[0]))
  for parent,score,e,aa in ranked[:a.max_parents_per_tx]:
   w.writerow([tx,parent,score,e,aa])
print(f'{len(by_pair)} original pairs; {len(by_tx)} transcripts retained')
