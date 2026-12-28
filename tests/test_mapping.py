"""Synthetic SAM and projection tests; no sequencing inputs required."""
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('prep',ROOT/'scripts/prepare_mapping_reference.py')
prep=importlib.util.module_from_spec(spec)
spec.loader.exec_module(prep)

class MappingTests(unittest.TestCase):
    def test_projection(self):
        self.assertEqual(prep.project(101,120,96,205,'+'),(6,25))
        self.assertEqual(prep.project(181,200,96,205,'-'),(6,25))

    def test_alignment_subsets(self):
        def sam(q,flag,ascore):
            return f'{q}\t{flag}\t5\t1\t30\t20M\t*\t0\t0\t'+'A'*20+'\t'+'I'*20+f'\tAS:i:{ascore}\n'
        original='@HD\tVN:1.6\tSO:queryname\n'+sam('a',0,20)+sam('b',0,20)+sam('b',256,19)+sam('c',0,20)+sam('c',256,20)
        with tempfile.TemporaryDirectory() as d:
            tagged=subprocess.run([sys.executable,str(ROOT/'scripts/add_bowtie2_multimap_tags.py'),'--k','20','--sample','synthetic','--dataset','synthetic','--summary',str(Path(d)/'summary.tsv')],input=original,text=True,check=True,capture_output=True).stdout
            for mode, expected in [('all-primary',['a','b','c']),('single-best',['a','b']),('single-reported',['a'])]:
                out=subprocess.run([sys.executable,str(ROOT/'scripts/filter_reported_alignments.py'),mode],input=tagged,text=True,check=True,capture_output=True).stdout
                lines=[l.split('\t') for l in out.splitlines() if not l.startswith('@')]
                self.assertEqual([l[0] for l in lines],expected)
                self.assertTrue(all('NH:i:1' in l for l in lines))
                self.assertTrue(all(int(l[1]) & 0x100 == 0 for l in lines))
if __name__=='__main__': unittest.main()
