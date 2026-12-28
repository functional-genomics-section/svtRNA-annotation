#!/usr/bin/env python3
"""Construct the four canonical padded vtRNA targets and corresponding 17-feature GFFs."""
import argparse
import csv
import hashlib
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

def project(start, end, left, right, strand):
    return (start-left+1, end-left+1) if strand == '+' else (right-end+1, right-start+1)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('genome', type=Path, help='GRCh38 FASTA, with samtools faidx index')
    p.add_argument('output', type=Path)
    args=p.parse_args()
    seqids={line.split('\t')[0] for line in Path(str(args.genome)+'.fai').read_text().splitlines()}
    args.output.mkdir(parents=True,exist_ok=False)
    features={}
    precursors={}
    for l in (ROOT/'annotations/miRNA_like.gff3').read_text().splitlines():
        if l.startswith('#') or not l: continue
        f=l.split('\t'); at=dict(a.split('=',1) for a in f[8].split(';'))
        if f[2]=='miRNA_primary_transcript': precursors[at['ID']]=f
        elif f[2]=='miRNA' and at['Name']!='svtRNA1-3dup':
            features.setdefault(at['Derives_from'],[]).append(f)
    manifest=[]
    with (args.output/'canonical_pad5.fa').open('w') as fa, (args.output/'genomic_17.gff3').open('w') as gg, (args.output/'precursor_17.gff3').open('w') as pg:
        gg.write('##gff-version 3\n'); pg.write('##gff-version 3\n')
        # Expand the precursor to cover all annotated endpoints, then add 5 nt.
        for ident,f in precursors.items():
            c=f[0]; chrom=c if c in seqids else ('chr'+c if 'chr'+c in seqids else None)
            if chrom is None: raise ValueError(f'Missing chromosome {c}')
            st=f[6]; name=dict(a.split('=',1) for a in f[8].split(';'))['Name']
            left=min([int(f[3])]+[int(x[3]) for x in features[ident]])-5
            right=max([int(f[4])]+[int(x[4]) for x in features[ident]])+5
            seq=''.join(subprocess.check_output(['samtools','faidx',str(args.genome),f'{chrom}:{left}-{right}'],text=True).splitlines()[1:]).upper()
            if len(seq)!=right-left+1: raise ValueError(f'Incomplete reference: {name}')
            if st=='-': seq=seq.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
            fa.write(f'>{name}\n{seq}\n')
            manifest.append([name,chrom,left,right,st,len(seq),hashlib.sha256(seq.encode()).hexdigest()])
            for f in features[ident]:
                g=f.copy(); g[0]=chrom
                child=dict(a.split('=',1) for a in f[8].split(';'))['Name']
                g[8]=f'ID={child};Name={child}'
                gg.write('\t'.join(g)+'\n')
                a,b=project(int(f[3]),int(f[4]),left,right,st)
                g[0]=name; g[3:5]=[str(a),str(b)];g[6]='+'
                pg.write('\t'.join(g)+'\n')
    with (args.output/'target_manifest.tsv').open('w') as out:
        w=csv.writer(out,delimiter='\t');w.writerow(['name','chrom','start','end','strand','length','sha256']);w.writerows(manifest)

if __name__=='__main__': main()
