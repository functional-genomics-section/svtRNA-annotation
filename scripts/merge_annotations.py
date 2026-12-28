#!/usr/bin/env python3
"""Combine the user-supplied human miRBase GFF3 with one svtRNA catalog."""
import argparse
from pathlib import Path

def rows(path, prefix):
    for line in path.read_text().splitlines():
        if line == '##FASTA':
            break
        if not line.strip() or line.startswith('#'):
            continue
        f = line.split('\t')
        if len(f) != 9:
            raise ValueError(f'Malformed GFF row in {path}')
        if f[2] not in ('miRNA', 'miRNA_primary_transcript'):
            continue
        chrom = f[0].removeprefix('chr')
        f[0] = prefix + chrom
        attrs = dict(x.split('=',1) for x in f[8].split(';') if '=' in x)
        if not attrs.get('Name'):
            raise ValueError(f'Missing Name attribute in {path}: {line}')
        yield f, attrs

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mirbase', type=Path, required=True)
    p.add_argument('--svtrna', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--chrom-prefix', choices=['chr','none'], default='none')
    args = p.parse_args()
    prefix = '' if args.chrom_prefix == 'none' else 'chr'
    mir, svt = list(rows(args.mirbase,prefix)), list(rows(args.svtrna,prefix))
    mn = {a['Name'] for f,a in mir if f[2]=='miRNA'}
    sn = {a['Name'] for f,a in svt if f[2]=='miRNA'}
    mi = {a.get('ID') for _,a in mir} - {None}
    si = {a.get('ID') for _,a in svt} - {None}
    if mn & sn or mi & si:
        raise SystemExit('miRBase and svtRNA annotations overlap in IDs or feature names; check reference version')
    if not mn or not sn:
        raise SystemExit('Both catalogs must contain mature features')
    if len(sn) != sum(f[2]=='miRNA' for f,a in svt):
        raise SystemExit('Duplicate svtRNA Name')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('x') as out:
        out.write('##gff-version 3\n')
        for f,_ in mir+svt:
            out.write('\t'.join(f)+'\n')
    print(f'{len(mn)} distinct miRNA names; {len(sn)} distinct svtRNA counting intervals')
    if len(mn) != 2652:
        print('NOTE: manuscript miRBase reference contained 2,652 distinct mature names; check version and assembly.')
if __name__ == '__main__':
    main()
