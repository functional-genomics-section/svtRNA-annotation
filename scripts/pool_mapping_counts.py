#!/usr/bin/env python3
"""Derive mapping plot inputs from matched AGO featureCounts matrices."""
from pathlib import Path
import argparse, csv, math, re
ROOT=Path(__file__).resolve().parents[1]
def table(p):
    with p.open() as f: return list(csv.DictReader(f,delimiter='\t'))
def gff(p):
    d={}
    for line in p.read_text().splitlines():
        if not line or line.startswith('#'): continue
        f=line.split('\t')
        if f[2]!='miRNA': continue
        n=dict(a.split('=',1) for a in f[8].split(';'))['Name']
        if n=='svtRNA1-3dup': continue
        if n=='svtRNA1-3b': n='svtRNA1-3a'
        key=(f[0].removeprefix('chr'),int(f[3]),int(f[4]),f[6])
        if key in d: raise ValueError(f'Duplicate interval {key}')
        d[key]=n
    if len(d)!=17: raise ValueError(f'Expected 17 features in {p}')
    return d
def pool(path,coordinate_map,expected_samples):
    with path.open() as f:
        it=csv.reader((l for l in f if l.strip() and not l.startswith('#')),delimiter='\t')
        hdr=next(it)
        if hdr[:6]!=['Geneid','Chr','Start','End','Strand','Length']: raise ValueError(f'Wrong header: {path}')
        sample=[re.search(r'SRR\d+',Path(s).name,re.I) for s in hdr[6:]]
        if not all(sample) or len(sample)!=len(expected_samples) or {m.group().upper() for m in sample}!=expected_samples: raise ValueError(f'Wrong/missing/duplicate AGO accession: {path}')
        counts={}
        for r in it:
            if not r[0].startswith('svtRNA'): continue
            key=(r[1].removeprefix('chr'),int(r[2]),int(r[3]),r[4])
            if key not in coordinate_map: raise ValueError(f'Unexpected feature interval {key} in {path}')
            n=coordinate_map[key];vals=[float(v) for v in r[6:]]
            if n in counts or len(vals)!=len(sample) or not all(math.isfinite(x) and x>=0 for x in vals): raise ValueError(f'Invalid counts for {n} in {path}')
            counts[n]=math.fsum(vals)
        if set(counts)!=set(coordinate_map.values()): raise ValueError(f'Incomplete feature set: {path}')
        return counts
def write(path,rows):
    with path.open('x') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for opt in ('genomic','precursor','precursor-gff','all-primary','single-best','single-reported','output'):
        p.add_argument('--'+opt,required=True,type=Path)
    a=p.parse_args()
    ids={r['sample_id'] for r in table(ROOT/'config/ago_samples.tsv')}
    genomic=gff(ROOT/'annotations/miRNA_like.gff3'); projected=gff(a.precursor_gff)
    if set(genomic.values())!=set(projected.values()): raise ValueError('GFF feature names differ')
    A=pool(a.genomic,genomic,ids); P=pool(a.precursor,projected,ids)
    B=pool(a.all_primary,genomic,ids); C=pool(a.single_best,genomic,ids); D=pool(a.single_reported,genomic,ids)
    a.output.mkdir(parents=True,exist_ok=False)
    relative=[]; ambiguity=[]
    for n in sorted(A):
        if A[n]<=0 or not 0<=D[n]<=C[n]<=B[n] or B[n]<=0: raise ValueError(f'Invalid pooled denominators/subsets: {n}')
        relative.append(dict(feature=n,n_samples=len(ids),genome_default=A[n],canonical_pad5_default=P[n],genome_strict_NH1=D[n],genome_single_best=C[n]))
        ambiguity.append(dict(Geneid=n,B_all_primary_pooled=B[n],C_single_best_pooled=C[n],D_strict_NH1_pooled=D[n],strict_unique_percent=100*D[n]/B[n],multiple_one_best_percent=100*(C[n]-D[n])/B[n],equal_best_percent=100*(B[n]-C[n])/B[n]))
    write(a.output/'mapping_comparison.tsv',relative)
    write(a.output/'mapping_ambiguity.tsv',ambiguity)
if __name__=='__main__': main()
