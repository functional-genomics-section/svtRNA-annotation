"""Tests of the endpoint algorithms and reproducibility of the two catalogs."""
import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from annotate_svtRNAs import (  # noqa: E402
    Fragment, Precursor, PROFILES, aggregate_predictions, annotate,
    first_collapse, load_aggregates, name_fragments, second_collapse,
)


def tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def identity(row):
    return (row['seqid'].removeprefix('chr'), int(row['start']), int(row['end']),
            row['strand'], row['name'], Decimal(row['score']))


class AnnotationTests(unittest.TestCase):
    def setUp(self):
        self.plus = Precursor('1', 100, 200, '+', 'vtRNA1', 'P1')
        self.minus = Precursor('2', 100, 200, '-', 'vtRNA2', 'P2')
        self.params = PROFILES['mirna-like']

    def fragment(self, start, end, score=100, precursor=None):
        return Fragment(precursor or self.plus, start, end, Decimal(score))

    def test_raw_parser_aggregation_and_locus_filter(self):
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            a, b = folder/'a.gff', folder/'b.gff.gz'
            def gff(chrom, feature, start, end, score):
                return f'{chrom}\tFM\t{feature}\t{start}\t{end}\t{score}\t.\t.\t.\n'
            a.write_text('# header\n' + gff('chr1','sncdRNA',98,115,40)
                         + gff('1','exon',98,115,40)
                         + gff('1','sncdRNA',97,115,1000)
                         + gff('chr2','sncdRNA',183,202,110)
                         + gff('chr3','sncdRNA',98,115,2000))
            with gzip.open(b, 'wt') as handle:
                handle.write(gff('1','sncdRNA',98,115,60))
            fragments, manifest = aggregate_predictions([a,b], [self.plus,self.minus], 2)
            self.assertEqual(len(fragments),2)
            self.assertEqual(sum(m['locus_predictions'] for m in manifest),3)
            self.assertEqual(sum(m['rows_scanned'] for m in manifest),6)
            self.assertEqual({f.key: f.score for f in fragments}, {
                ('1',98,115,'+'):Decimal(100),('2',183,202,'-'):Decimal(110)})
            self.assertEqual(next(f for f in fragments if f.precursor==self.minus).five_prime,202)

    def test_moving_representative_and_no_score_summing(self):
        fragments = [self.fragment(110,128,300), self.fragment(110,131,120),
                     self.fragment(110,134,99), self.fragment(111,134,500)]
        groups = first_collapse(fragments, self.params)
        self.assertEqual(len(groups),2)
        self.assertEqual(groups[0][0],fragments[2])
        self.assertEqual(len(groups[0][1]),3)
        final, filtered, *_ = annotate(fragments,[self.plus],self.params)
        # The longest representative fails score; the shorter high-score
        # members do not rescue that group.
        self.assertEqual(filtered,[fragments[3]])
        self.assertEqual(final,[fragments[3]])

    def test_negative_strand_first_collapse(self):
        fragments = [self.fragment(150,170,130,self.minus),
                     self.fragment(147,170,110,self.minus),
                     self.fragment(147,171,500,self.minus)]
        groups = first_collapse(fragments,self.params)
        self.assertEqual(len(groups),2)
        self.assertEqual(groups[0][0],fragments[1])
        self.assertEqual(groups[0][0].score,110)

    def test_fixed_anchor_tie_break_and_score_sum(self):
        fragments = [self.fragment(110,130,100), self.fragment(111,131,300),
                     self.fragment(112,132,200)]
        groups = second_collapse(fragments,self.params)
        self.assertEqual(len(groups),2)
        self.assertEqual((groups[0][0].start,groups[0][0].end,groups[0][0].score),
                         (111,131,400))
        self.assertEqual(groups[1][0],fragments[2])
        # A nearby 5' end alone cannot merge divergent 3' ends.
        self.assertEqual(len(second_collapse([fragments[0], self.fragment(111,135)],self.params)),2)

    def test_length_and_score_boundaries(self):
        fragments = [self.fragment(100,117,100), self.fragment(130,156,100),
                     self.fragment(160,176,100), self.fragment(180,197,99)]
        final, _, _, _, summary = annotate(fragments,[self.plus],self.params)
        self.assertEqual([f.length for f in final],[18,27])
        self.assertEqual(dict(summary)['length_filter'],3)
        self.assertEqual(dict(summary)['score_filter'],2)

    def test_total_equal_length_retains_earlier_genomic_row(self):
        fragments = [self.fragment(120,139,100,self.minus),
                     self.fragment(121,140,200,self.minus)]
        final, _, _, audit, _ = annotate(fragments,[self.minus],PROFILES['total'])
        self.assertEqual(final,[fragments[0]])
        self.assertFalse(audit)

    def test_naming_negative_strand_shorter_first_at_shared_5prime(self):
        fragments = [self.fragment(150,175,100,self.minus), self.fragment(156,175,100,self.minus),
                     self.fragment(100,121,100,self.minus)]
        named = name_fragments(fragments,[self.minus],None)
        self.assertEqual([(f.start,name) for f,name,_ in named],
                         [(156,'svtRNA2a'),(150,'svtRNA2b'),(100,'svtRNA2c')])

    def test_invalid_raw_record_fails_by_default(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/'bad.gff'
            path.write_text('chr1\tFM\tsncdRNA\t100\t117\tbad\t.\t.\t.\n')
            with self.assertRaises(ValueError):
                aggregate_predictions([path],[self.plus],2)
            result, manifest = aggregate_predictions([path],[self.plus],2,True)
            self.assertEqual(result,[])
            self.assertEqual(manifest[0]['invalid_rows_skipped'],1)

    def test_duplicate_aggregate_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/'bad.tsv'
            path.write_text('seqid\tstart\tend\tscore\n1\t100\t117\t100\nchr1\t100\t117\t100\n')
            with self.assertRaises(ValueError):
                load_aggregates(path,[self.plus],2)

    def test_total_inclusive_length_range(self):
        params = PROFILES['total']
        self.assertEqual((params.min_length, params.max_length), (18,36))
        for length, expected in [(17,False),(18,True),(36,True),(37,False)]:
            f = self.fragment(120, 119+length)
            self.assertEqual(bool(annotate([f],[self.plus],params)[0]), expected)


if __name__=='__main__':
    unittest.main()
