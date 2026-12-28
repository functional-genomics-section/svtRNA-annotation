#!/usr/bin/env python3
"""Calculate linear RPM, composition, fragment selection and assignment statistics."""
from __future__ import annotations
import argparse, csv, re, statistics
from pathlib import Path
from collections import defaultdict
import numpy as np

HERE = Path(__file__).resolve().parents[1]
KEYS = ("miRNA_like_AGO", "miRNA_like_normal", "miRNA_like_tumor", "Total_normal", "Total_tumor")
def fail(s): raise ValueError(s)
def require(x,s):
    if not x: fail(s)
def tsv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f: return list(csv.DictReader(f,delimiter="\t"))
def write_tsv(path, rows):
    if not rows:return
    with Path(path).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",extrasaction="raise")
        w.writeheader(); w.writerows(rows)
def family(n): return re.match(r"svtRNA[12]-[123]",n).group()[1:]
def chrkey(c): return re.sub(r"^chr","",str(c))
def coord(c,s,e,t): return (chrkey(c),int(s),int(e),t)
def annof(k): return "miRNA_like" if k.startswith("miRNA_like") else "Total"
def coll(k): return k.rsplit("_",1)[1]
def get_id(s):
    base=Path(str(s)).name
    if re.sub(r"\.bam$","",base,flags=re.I).lower() in {"all","aggregate","pooled"}:return None
    m=re.search(r"SRR\d+",base,re.I)
    require(m is not None,f"No SRR accession in sample column: {s}")
    return m.group().upper()
def row_reader(path):
    with Path(path).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.reader((l for l in f if not l.startswith("#")),delimiter="\t"))
def by_samples(headers,expected,label):
    ids=[get_id(h) for h in headers]
    actual=[i for i in ids if i is not None]
    require(len(actual)==len(set(actual)) and set(actual)==set(expected),f"{label}: unexpected/missing/duplicate sample IDs")
    require(ids.count(None)<=1 and (None not in ids or label.endswith("normal")),f"{label}: unexpected aggregate column")
    return [ids.index(s) for s in expected]

def read_gff(path):
    g,pr={},{}
    for l in Path(path).read_text().splitlines():
        if not l or l.startswith("#"):continue
        c,_,typ,s,e,_,st,_,at=l.split("\t")
        name=dict(a.split("=",1) for a in at.split(";") if "=" in a)["Name"]
        key=coord(c,s,e,st)
        if typ=="miRNA_primary_transcript":pr[name]=key
        elif typ=="miRNA" and name.startswith("svtRNA"):
            require(name not in g and key not in g.values(),f"Duplicate GFF feature {name}")
            g[name]=key
    return g,pr

def read_count(path,k,expected,gff,rule):
    rows=row_reader(path);h=rows[0]
    require(h[:6]==["Geneid","Chr","Start","End","Strand","Length"],f"Incorrect featureCounts header: {path}")
    ix=by_samples(h[6:],expected,k); seen=set(); names=[]; mat=[]
    reverse={v:n for n,v in gff.items()}
    for row in rows[1:]:
        name=row[0]
        if name.startswith("svtRNA"):
            cr=coord(*row[1:5]);require(cr in reverse,f"{k}: unknown interval {cr}")
            name=reverse[cr];require(cr not in seen,f"{k}: repeated interval {cr}");seen.add(cr)
            require(int(row[5])==cr[2]-cr[1]+1,f"{k}: wrong featureCounts length for {name}")
        names.append(name);mat.append([float(row[6+j]) for j in ix])
    require(seen==set(reverse),f"{k}: final counting intervals not all present")
    require(len(set(names))==len(names),f"{k}: duplicate feature names after correction")
    require(len(names)-len(gff)==2652,f"{k}: expected 2652 miRNA rows")
    a=np.array(mat,dtype=float);require(np.isfinite(a).all() and (a>=0).all(),f"{k}: invalid counts")
    den=a.sum(axis=0);require((den>0).all(),f"{k}: zero library")
    src,dst=rule["source_name"],rule["target_name"]
    i,j=names.index(src),names.index(dst)
    donor=a[i].copy();before=a[j].copy()
    a[j]+=a[i];a=np.delete(a,i,axis=0);names.pop(i)
    require(np.allclose(a.sum(axis=0),den,rtol=0,atol=1e-6),f"{k}: count loss")
    rpm=a/den*1e6
    require(np.allclose(rpm.sum(axis=0),1e6,rtol=0,atol=1e-6),f"{k}: RPM sums not 1e6")
    return dict(names=names, rows={n:i for i,n in enumerate(names)},samples=expected,counts=a,
                den=den,rpm=rpm,log=np.log10(rpm+1),donor=donor,before=before,recipient=dst)

def read_summary(path,k,expected):
    rows=row_reader(path);require(rows[0][0]=="Status",f"Not a featureCounts summary: {path}")
    ix=by_samples(rows[0][1:],expected,k)
    status=[r[0] for r in rows[1:]]
    require(len(status)==len(set(status)) and "Assigned" in status and "Unassigned_Unmapped" in status,f"{k}: invalid statuses")
    a=np.array([[int(r[1+j]) for j in ix] for r in rows[1:]],dtype=np.int64)
    require((a>=0).all(),f"{k}: negative summary count")
    total=a.sum(axis=0);assigned=a[status.index("Assigned")]; unmapped=a[status.index("Unassigned_Unmapped")]
    require((total>0).all(),f"{k}: empty summary")
    return {s:dict(total=int(t),assigned=int(a),unmapped=int(u),unassigned=int(t-a),
                   mapped=1-u/t,quant=a/t) for s,t,a,u in zip(expected,total,assigned,unmapped)}

def calculate(data,ago_map):
    comp={};classif={};ago_details=[]
    for k,x in data.items():
        sv=[n for n in x["names"] if n.startswith("svtRNA")]
        ix=[x["rows"][n] for n in sv]; sums=x["rpm"][ix].sum(axis=1)
        require(sums.sum()>0,f"No svtRNA signal {k}")
        fs={f:sum(v for n,v in zip(sv,sums) if family(n)==f) for f in {family(n) for n in sv}}
        comp[k]={n:dict(total_pct=100*v/sums.sum(),family_pct=100*v/fs[family(n)] if fs[family(n)] else None,
                         mean_rpm=v/len(x["samples"])) for n,v in zip(sv,sums)}
        if coll(k)!="AGO":
            ref=x["log"][(x["counts"]>0).any(axis=1)]
            threshold=np.quantile(ref,.8,axis=0,method="linear")
            counts=(x["log"][ix]>threshold).sum(axis=1)
            classif[k]={n:int(c) for n,c in zip(sv,counts)}
        else:
            n_pass=defaultdict(int)
            for ds in sorted(set(ago_map.values())):
                si=[i for i,s in enumerate(x["samples"]) if ago_map[s]==ds]
                v=np.log10(1+1e6*x["counts"][:,si].sum(axis=1)/x["den"][si].sum())
                mir=np.array([v[i] for i,n in enumerate(x["names"]) if not n.startswith("svtRNA") and v[i]>0])
                require(len(mir)>0,f"No detected miRNAs {ds}")
                ref=mir.mean()
                for n in sv:
                    z=v[x["rows"][n]];yes=int(z>ref);n_pass[n]+=yes
                    ago_details.append(dict(dataset=ds,svtRNA=n,n_libraries=len(si),log10_RPM=z,miRNA_mean_log10_RPM=ref,
                                            miRNA_median_log10_RPM=np.median(mir),n_detected_miRNAs=len(mir),passes=yes))
            classif[k]=dict(n_pass)
    final={}
    for ann in ("miRNA_like","Total"):
        nn,tt=classif[ann+"_normal"],classif[ann+"_tumor"]
        a=classif.get(ann+"_AGO")
        final[ann]={n:dict(normal=nn[n],tumor=tt[n],ago=a[n] if a else None,
             normal_pass=int(nn[n]>=8),tumor_pass=int(tt[n]>=12),selected=int(nn[n]>=8 and tt[n]>=12 and (a is None or a[n]>=2))) for n in nn}
    return comp,final,ago_details


def main():
    p=argparse.ArgumentParser(description="Calculate manuscript composition and selection from interval-level featureCounts files")
    for k in KEYS:
        p.add_argument('--'+k.replace('_','-'),dest=k,required=True,type=Path)
    p.add_argument('--output',required=True,type=Path)
    a=p.parse_args()
    config=HERE/'config'
    a.output.mkdir(parents=True,exist_ok=False)
    ago_map={r['sample_id']:r['dataset'] for r in tsv(config/'ago_samples.tsv')}
    cell=tsv(config/'cellular_samples.tsv')
    sets={'AGO':list(ago_map),'normal':[r['sample_id'] for r in cell if r['collection']=='normal'],
          'tumor':[r['sample_id'] for r in cell if r['collection']=='tumor']}
    equiv={r['annotation'].replace('-','_'):r for r in tsv(config/'sequence_equivalences.tsv')}
    origins={(r['annotation'].replace('-','_'),coord(r['chrom'],r['start'],r['end'],r['strand'])):r['origin'] for r in tsv(config/'feature_origins.tsv')}
    gffs={ann:read_gff(HERE/'annotations'/f'{ann}.gff3')[0] for ann in ('miRNA_like','Total')}
    data={}; summary={}; sample_rows=[]
    for k in KEYS:
        f=getattr(a,k); ann=annof(k); samples=sets[coll(k)]
        data[k]=read_count(f,k,samples,gffs[ann],equiv[ann])
        summary[k]=read_summary(str(f)+'.summary',k,samples)
        for samp,val in summary[k].items(): sample_rows.append(dict(collection=k,sample=samp,**val))
    mirsets=[{n for n in x['names'] if not n.startswith('svtRNA')} for x in data.values()]
    require(all(m==mirsets[0] for m in mirsets),'miRNA feature sets differ')
    comp,sel,details=calculate(data,ago_map)
    write_tsv(a.output/'sample_statistics.tsv',sample_rows)
    write_tsv(a.output/'composition.tsv',[dict(collection=k,svtRNA=n,origin=origins[(annof(k),gffs[annof(k)][n])],length_nt=gffs[annof(k)][n][2]-gffs[annof(k)][n][1]+1,**v) for k,c in comp.items() for n,v in c.items()])
    write_tsv(a.output/'selection.tsv',[dict(annotation=ann,svtRNA=n,**v) for ann,c in sel.items() for n,v in c.items()])
    write_tsv(a.output/'ago_selection.tsv',details)
    write_tsv(a.output/'donor_counts.tsv',[dict(collection=k,features=len(x['names']),libraries=len(x['samples']),donor_counts=float(x['donor'].sum())) for k,x in data.items()])
    # Mean per-library mapping and assignment statistics use the miRNA-like quantification.
    rows=[]
    for group in ('AGO','normal','tumor'):
        ss=list(summary['miRNA_like_'+group].values())
        rows.append(dict(collection=group,n=len(ss),mean_mapped_fraction=statistics.mean(x['mapped'] for x in ss),
                  mean_assigned_reads=statistics.mean(x['assigned'] for x in ss),
                  sd_assigned_reads=statistics.stdev(x['assigned'] for x in ss),
                  mean_quantification_fraction=statistics.mean(x['quant'] for x in ss),
                  sd_quantification_fraction=statistics.stdev(x['quant'] for x in ss)))
    write_tsv(a.output/'main_table2_summary.tsv',rows)
    for k,x in data.items():
        with (a.output/f'{k}_RPM.tsv').open('w') as out:
            w=csv.writer(out,delimiter='\t');w.writerow(['feature',*x['samples']]);w.writerows([n,*v] for n,v in zip(x['names'],x['rpm']))
    print('Computed expression, composition, selection and assignment summaries in',a.output)

if __name__=='__main__': main()
