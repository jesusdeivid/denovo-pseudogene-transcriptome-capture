#!/usr/bin/env python3
"""Parallel, resumable pairwise Exonerate using local FASTA indexing via pyfaidx."""
import argparse, concurrent.futures, csv, hashlib, os, pathlib, subprocess, sys, tempfile, threading
from pyfaidx import Fasta
p=argparse.ArgumentParser()
p.add_argument('--pairs',required=True)
p.add_argument('--proteins',required=True)
p.add_argument('--transcripts',required=True)
p.add_argument('--outdir',required=True)
p.add_argument('--jobs',type=int,default=20)
p.add_argument('--exonerate',default='exonerate')
a=p.parse_args()
if a.jobs<1: raise SystemExit('jobs must be >=1')
base=pathlib.Path(a.outdir); base.mkdir(parents=True,exist_ok=True)
with open(a.pairs) as fh:
 rows=list(csv.DictReader(fh,delimiter='\t'))
if not rows: raise SystemExit('No pairs to run')
# Create separate FASTA per pair to prevent all-vs-all. Read FASTA through indexed pyfaidx.
proteins=Fasta(a.proteins,as_raw=True,sequence_always_upper=True)
transcripts=Fasta(a.transcripts,as_raw=True,sequence_always_upper=True)
local=threading.local()
manifest=[]
for i,row in enumerate(rows):
 tx,par=row['transcript'],row['parent']
 if tx not in transcripts or par not in proteins: raise SystemExit(f'Missing sequence for pair: {tx} / {par}')
 key=hashlib.sha256((tx+'\t'+par).encode()).hexdigest()[:20]
 manifest.append((i,tx,par,key))
with open(base/'manifest.tsv','w') as fh:
 fh.write('index\ttranscript\tparent\tkey\n')
 for i,tx,par,key in manifest: fh.write(f'{i}\t{tx}\t{par}\t{key}\n')
def run(item):
 i,tx,par,key=item
 dest=base/f'{key}.vulgar'; done=base/f'{key}.OK'; err=base/f'{key}.stderr'
 if done.exists() and dest.exists(): return ('skip',key)
 if not hasattr(local,'proteins'):
  local.proteins=Fasta(a.proteins,as_raw=True,sequence_always_upper=True)
  local.transcripts=Fasta(a.transcripts,as_raw=True,sequence_always_upper=True)
 with tempfile.TemporaryDirectory(prefix='exo_',dir=base) as td:
  q=pathlib.Path(td)/'q.fa'; t=pathlib.Path(td)/'t.fa'; tmp=pathlib.Path(td)/'result.vulgar'
  q.write_text('>'+par+'\n'+str(local.proteins[par])+'\n')
  t.write_text('>'+tx+'\n'+str(local.transcripts[tx])+'\n')
  with open(tmp,'w') as stdout, open(err,'w') as stderr:
   cmd=[a.exonerate,'--model','protein2dna','--frameshift','-9','--percent','60','--bestn','1','--showalignment','no','--showvulgar','yes','--ryo','','--query',str(q),'--target',str(t)]
   ret=subprocess.run(cmd,stdout=stdout,stderr=stderr).returncode
  if ret!=0: return ('fail',key)
  os.replace(tmp,dest)
  done.touch()
 return ('done',key)
failed=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as pool:
 for n,(status,key) in enumerate(pool.map(run,manifest),1):
  if status=='fail': failed.append(key)
  if n%100==0 or n==len(manifest): print(f'{n}/{len(manifest)} pairs; last={status}',flush=True)
if failed: raise SystemExit(f'{len(failed)} exonerate pairs failed; see {base}/*.stderr')
combined=base.parent/'exonerate.vulgar'
with open(str(combined)+'.tmp','w') as out:
 for _,_,_,key in manifest:
  with open(base/f'{key}.vulgar') as fh:
   for line in fh:
    if line.startswith('vulgar:'): out.write(line)
os.replace(str(combined)+'.tmp',combined)
print('Exonerate complete:',combined)
