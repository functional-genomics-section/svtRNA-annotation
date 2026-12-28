#!/usr/bin/env python3
"""Select mapped primary SAM records by reported alignment multiplicity."""
import argparse
import sys

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('mode', choices=['all-primary','single-best','single-reported'])
args=p.parse_args()
for line in sys.stdin:
    if line.startswith('@'):
        sys.stdout.write(line)
        continue
    f=line.rstrip('\n').split('\t')
    if int(f[1]) & (0x4|0x100|0x800):
        continue
    tags={a.split(':',2)[0]:a.split(':',2)[2] for a in f[11:] if a.count(':')>=2}
    if 'NH' not in tags or 'ZB' not in tags:
        raise SystemExit('Missing NH/ZB: tag name-sorted Bowtie2 -k SAM first')
    nh,zb=int(tags['NH']),int(tags['ZB'])
    if args.mode=='single-best' and zb!=1 or args.mode=='single-reported' and nh!=1:
        continue
    # Preserve original NH for auditing; counting uses one eligible primary record.
    f=f[:11]+[a for a in f[11:] if a.split(':',1)[0] not in ('NH','ZN')]
    f.extend((f'ZN:i:{nh}','NH:i:1'))
    sys.stdout.write('\t'.join(f)+'\n')
