#!/usr/bin/env python3
"""Annotate small vault RNAs from FlaiMapper fragment predictions.

Two profiles define the endpoint grouping and length criteria. Both retain
all selected genomic intervals, including intervals with identical RNA
sequences at different loci. Requires Python 3.10+ (standard library only).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from dataclasses import dataclass, replace
from decimal import Decimal, InvalidOperation
from pathlib import Path
from urllib.parse import quote


@dataclass(frozen=True)
class Precursor:
    seqid: str
    start: int
    end: int
    strand: str
    name: str
    id: str

    def contains(self, seqid: str, start: int, end: int, margin: int) -> bool:
        return (chromosome(seqid) == chromosome(self.seqid)
                and self.start - margin <= start <= end <= self.end + margin)


@dataclass(frozen=True)
class Fragment:
    precursor: Precursor
    start: int
    end: int
    score: Decimal

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    @property
    def five_prime(self) -> int:
        return self.end if self.precursor.strand == '-' else self.start

    @property
    def three_prime(self) -> int:
        return self.start if self.precursor.strand == '-' else self.end

    @property
    def key(self) -> tuple[str, int, int, str]:
        return (chromosome(self.precursor.seqid), self.start, self.end,
                self.precursor.strand)


@dataclass(frozen=True)
class Parameters:
    mode: str
    min_length: int
    max_length: int
    min_score: Decimal
    margin: int
    first_five_prime: int
    first_three_prime: int
    second_five_prime: int | None
    second_three_prime: int | None


PROFILES = {
    'mirna-like': Parameters('mirna-like', 18, 27, Decimal(100), 2, 0, 3, 1, 3),
    'total': Parameters('total', 18, 36, Decimal(100), 2, 3, 3, None, None),
}
DEFAULT_PRECURSORS = Path(__file__).resolve().parents[1] / 'config' / 'precursors_GRCh38.tsv'


def chromosome(value: str) -> str:
    """Treat chr5 and 5 as equivalent, but preserve the configured output label."""
    return value[3:] if value.startswith('chr') else value


def decimal_score(value: str) -> Decimal:
    score = Decimal(value)
    if not score.is_finite() or score < 0:
        raise ValueError('score must be finite and nonnegative')
    return score


def score_text(value: Decimal) -> str:
    text = format(value, 'f')
    return text.rstrip('0').rstrip('.') if '.' in text else text


def read_tsv(path: Path, columns: tuple[str, ...]):
    with path.open(encoding='utf-8', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not set(columns).issubset(reader.fieldnames or []):
            raise ValueError(f'{path}: required columns: {", ".join(columns)}')
        yield from reader


def load_precursors(path: Path, margin: int) -> list[Precursor]:
    result = []
    for row in read_tsv(path, ('seqid', 'start', 'end', 'strand', 'name', 'id')):
        p = Precursor(row['seqid'], int(row['start']), int(row['end']),
                      row['strand'], row['name'], row['id'])
        if (p.start < 1 or p.end < p.start or p.strand not in ('+', '-')
                or not all((p.seqid, p.name, p.id)) or any(c.isspace() for c in p.seqid)):
            raise ValueError(f'Invalid precursor: {p}')
        result.append(p)
    if not result:
        raise ValueError('No precursors supplied')
    for field in ('name', 'id'):
        if len({getattr(p, field) for p in result}) != len(result):
            raise ValueError(f'Precursor {field} values must be unique')
    # Unique locus assignment is required; do not silently assign a fragment
    # to two precursors with overlapping padded genomic regions.
    for i, p in enumerate(result):
        for q in result[i+1:]:
            if (chromosome(p.seqid) == chromosome(q.seqid)
                    and p.start - margin <= q.end + margin
                    and q.start - margin <= p.end + margin):
                raise ValueError(f'Overlapping padded precursor regions: {p.name}, {q.name}')
    return result


def open_text(path: Path):
    return gzip.open(path, 'rt', encoding='utf-8') if path.suffix == '.gz' else path.open(encoding='utf-8')


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def aggregate_predictions(paths: list[Path], precursors: list[Precursor],
                          margin: int, skip_invalid: bool = False):
    """Stream GFF records, keeping only sncdRNA rows.

    The locus supplies biological strand: FlaiMapper predictions may be
    unstranded. Scores of identical genomic intervals are added. Companion
    exon records are ignored. Memory use scales with retained coordinates. Keep these considerations in mind.
    """
    by_chrom = defaultdict(list)
    for p in precursors:
        by_chrom[chromosome(p.seqid)].append(p)
    aggregates = {}
    manifest = []
    for path in paths:
        rows = observations = invalid = 0
        with open_text(path) as handle:
            for line_number, line in enumerate(handle, 1):
                if line.startswith('##FASTA'):
                    break
                if not line.strip() or line.startswith('#'):
                    continue
                rows += 1
                fields = line.rstrip('\r\n').split('\t')
                try:
                    if len(fields) != 9:
                        raise ValueError('expected nine tab-separated GFF columns')
                    seqid, _, feature, start, end, score, _, _, _ = fields
                    if feature != 'sncdRNA' or chromosome(seqid) not in by_chrom:
                        continue
                    start, end = int(start), int(end)
                    if start < 1 or end < start:
                        raise ValueError('invalid one-based inclusive coordinates')
                    p = next((p for p in by_chrom[chromosome(seqid)]
                              if p.contains(seqid, start, end, margin)), None)
                    if p is None:
                        continue
                    fragment = Fragment(p, start, end, decimal_score(score))
                except (ValueError, InvalidOperation) as exc:
                    if not skip_invalid:
                        raise ValueError(f'{path}:{line_number}: {exc}') from exc
                    invalid += 1
                    continue
                observations += 1
                old = aggregates.get(fragment.key)
                aggregates[fragment.key] = replace(fragment, score=fragment.score + old.score) if old else fragment
        manifest.append(dict(file=str(path), sha256=sha256(path), rows_scanned=rows,
                             locus_predictions=observations, invalid_rows_skipped=invalid))
        print(f'{path.name}: {rows:,} records, {observations:,} locus predictions'
              f', {invalid:,} invalid records skipped', file=sys.stderr)
    return list(aggregates.values()), manifest


def load_aggregates(path: Path, precursors: list[Precursor], margin: int):
    """Read an already aggregated locus table; duplicates are not summed."""
    result = {}
    for row in read_tsv(path, ('seqid', 'start', 'end', 'score')):
        start, end = int(row['start']), int(row['end'])
        if start < 1 or end < start:
            raise ValueError(f'{path}: invalid coordinates: {row}')
        matches = [p for p in precursors if p.contains(row['seqid'], start, end, margin)]
        if len(matches) != 1:
            raise ValueError(f'{path}: aggregate must belong to exactly one padded precursor: {row}')
        f = Fragment(matches[0], start, end, decimal_score(row['score']))
        if f.key in result:
            raise ValueError(f'{path}: repeated aggregate coordinate {f.key}')
        result[f.key] = f
    return list(result.values())


def scan_order(f: Fragment, mode: str):
    """Scan in ascending genomic order, using end before start for minus-strand miRNA-like fragments."""
    if mode == 'mirna-like' and f.precursor.strand == '-':
        return f.end, f.start
    return f.start, f.end


def nearby(a: Fragment, b: Fragment, five: int, three: int) -> bool:
    return (abs(a.five_prime - b.five_prime) <= five
            and abs(a.three_prime - b.three_prime) <= three)


def first_collapse(fragments: list[Fragment], params: Parameters):
    """Sequential endpoint grouping with a moving, longest representative.

    Equal lengths retain the earlier scan-order candidate. The representative
    keeps its exact-coordinate score; nearby-interval scores are not summed.
    Length and score filtering are performed *after* this grouping.
    """
    ordered = sorted(fragments, key=lambda f: scan_order(f, params.mode))
    groups = []
    if not ordered:
        return groups
    representative = ordered[0]
    members = [representative]
    for f in ordered[1:]:
        if nearby(representative, f, params.first_five_prime, params.first_three_prime):
            members.append(f)
            if f.length > representative.length:
                representative = f
        else:
            groups.append((representative, members))
            representative, members = f, [f]
    groups.append((representative, members))
    return groups


def second_collapse(fragments: list[Fragment], params: Parameters):
    """Group unassigned intervals close to a fixed anchor (non-transitive grouping prevents chaining adjacent fragments).

    Choose longest, then highest original score, then earlier scan order.
    Sum the scores of the selected group's members only after choosing the
    representative.
    """
    ordered = sorted(fragments, key=lambda f: scan_order(f, params.mode))
    groups = []
    used = set()
    for i, anchor in enumerate(ordered):
        if i in used:
            continue
        members = [anchor]
        used.add(i)
        for j in range(i + 1, len(ordered)):
            if j not in used and nearby(anchor, ordered[j], params.second_five_prime,
                                        params.second_three_prime):
                members.append(ordered[j])
                used.add(j)
        representative = max(members, key=lambda f: (f.length, f.score))
        groups.append((replace(representative, score=sum(f.score for f in members)), members))
    return groups


def annotate(aggregated: list[Fragment], precursors: list[Precursor], params: Parameters):
    by_locus = defaultdict(list)
    for f in aggregated:
        by_locus[f.precursor].append(f)
    final, first_audit, second_audit, filtered = [], [], [], []
    for p in precursors:
        groups = first_collapse(by_locus[p], params)
        selected = []
        for representative, members in groups:
            length_pass = params.min_length <= representative.length <= params.max_length
            score_pass = representative.score >= params.min_score
            first_audit.append(group_record(representative, members) | dict(
                passes_length=length_pass, passes_score=score_pass,
                retained=length_pass and score_pass))
            if length_pass and score_pass:
                selected.append(representative)
        filtered.extend(selected)
        if params.second_five_prime is None:
            final.extend(selected)
        else:
            for representative, members in second_collapse(selected, params):
                second_audit.append(group_record(representative, members))
                final.append(representative)
    summary = [('exact_coordinate_aggregation', len(aggregated)),
               ('first_endpoint_collapse', len(first_audit)),
               ('length_filter', sum(r['passes_length'] for r in first_audit)),
               ('score_filter', len(filtered))]
    if params.second_five_prime is not None:
        summary.append(('second_endpoint_collapse', len(final)))
    return final, filtered, first_audit, second_audit, summary


def fragment_record(f: Fragment) -> dict:
    return dict(seqid=f.precursor.seqid, start=f.start, end=f.end,
                strand=f.precursor.strand, precursor=f.precursor.name,
                length=f.length, score=score_text(f.score))


def group_record(rep: Fragment, members: list[Fragment]) -> dict:
    return fragment_record(rep) | dict(
        member_count=len(members),
        member_coordinates=';'.join(f'{f.start}-{f.end}' for f in members),
        member_scores=';'.join(score_text(f.score) for f in members))


def suffix(index: int) -> str:
    """Alphabetical suffixes: a ... z, aa, ab ..."""
    letters = ''
    while index:
        index, rem = divmod(index - 1, 26)
        letters = chr(97 + rem) + letters
    return letters


def name_fragments(fragments: list[Fragment], precursors: list[Precursor], aliases: Path | None):
    """Name in biological 5′ order; ties at 5′ order shorter intervals first.

    An optional coordinate-qualified name map changes labels only, never the
    selection. It can reserve a published identifier for an equivalent locus.
    """
    overrides = {}
    if aliases:
        for row in read_tsv(aliases, ('seqid', 'start', 'end', 'strand', 'name')):
            key = (chromosome(row['seqid']), int(row['start']), int(row['end']), row['strand'])
            if key in overrides or not row['name']:
                raise ValueError(f'Duplicate coordinate or empty name in {aliases}: {key}')
            overrides[key] = row['name']
        missing = set(overrides) - {f.key for f in fragments}
        if missing:
            raise ValueError(f'Name map contains unselected coordinates: {sorted(missing)}')
    named = []
    for p in precursors:
        ordered = sorted((f for f in fragments if f.precursor == p),
                         key=lambda f: (f.five_prime if p.strand == '+' else -f.five_prime,
                                        f.length))
        prefix = 's' + p.name if p.name.startswith('vtRNA') else p.name + '_'
        for i, f in enumerate(ordered, 1):
            name = overrides.get(f.key, prefix + suffix(i))
            named.append((f, name, f'{p.id}_{i}'))
    if len({name for _, name, _ in named}) != len(named):
        raise ValueError('Nonunique fragment names; check the name map')
    ids = [p.id for p in precursors] + [uid for _, _, uid in named]
    if len(set(ids)) != len(ids):
        raise ValueError('Nonunique GFF identifiers')
    return named


def write_tsv(path: Path, rows, fields):
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, delimiter='\t', fieldnames=fields, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def write_gff(path: Path, precursors: list[Precursor], named):
    """Write self-contained GFF3 using miRNA feature type for counting compatibility."""
    def esc(s):
        return quote(str(s), safe='-_.:')
    with path.open('w', encoding='utf-8') as handle:
        handle.write('##gff-version 3\n')
        for p in precursors:
            handle.write('\t'.join([p.seqid, '.', 'miRNA_primary_transcript', str(p.start),
                                    str(p.end), '.', p.strand, '.',
                                    f'ID={esc(p.id)};Alias={esc(p.id)};Name={esc(p.name)}']) + '\n')
            for f, name, uid in named:
                if f.precursor != p:
                    continue
                handle.write('\t'.join([p.seqid, '.', 'miRNA', str(f.start), str(f.end), '.',
                                        p.strand, '.', f'ID={esc(uid)};Alias={esc(uid)};'
                                        f'Name={esc(name)};Derives_from={esc(p.id)}']) + '\n')


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    inputs = p.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--input-dir', type=Path, help='Directory containing FlaiMapper predictions')
    inputs.add_argument('--inputs', type=Path, nargs='+', help='Explicit FlaiMapper GFF/GFF.gz paths')
    inputs.add_argument('--aggregated', type=Path, help='Already score-summed locus TSV (seqid,start,end,score)')
    p.add_argument('--pattern', action='append', help='Input glob, repeatable; default *.gff, *.gff3 and their gzip forms')
    p.add_argument('--mode', choices=PROFILES, required=True)
    p.add_argument('--precursors', type=Path, default=DEFAULT_PRECURSORS)
    p.add_argument('--name-map', type=Path, help='Optional TSV assigning names to selected exact coordinates')
    p.add_argument('--output-dir', type=Path, required=True)
    p.add_argument('--min-length', type=int, help='Inclusive minimum length; default from mode')
    p.add_argument('--max-length', type=int, help='Inclusive maximum length; default from mode')
    p.add_argument('--min-score', type=decimal_score, help='Minimum score; default 100')
    p.add_argument('--margin', type=int, help='Precursor flank tolerance; default 2 nt')
    p.add_argument('--first-five-prime', type=int, help='First collapse 5′ tolerance; default from mode')
    p.add_argument('--first-three-prime', type=int, help='First collapse 3′ tolerance; default from mode')
    p.add_argument('--second-five-prime', type=int, help='Second collapse 5′ tolerance (miRNA-like only)')
    p.add_argument('--second-three-prime', type=int, help='Second collapse 3′ tolerance (miRNA-like only)')
    p.add_argument('--skip-invalid', action='store_true', help='Skip and count malformed raw GFF records instead of failing')
    return p.parse_args()


def main():
    args = parse_args()
    base = PROFILES[args.mode]
    params = replace(base, **{k: getattr(args, k) for k in (
        'min_length', 'max_length', 'min_score', 'margin', 'first_five_prime', 'first_three_prime',
        'second_five_prime', 'second_three_prime') if getattr(args, k) is not None})
    if not 1 <= params.min_length <= params.max_length:
        raise ValueError('Require 1 <= min-length <= max-length')
    if args.mode == 'total' and (args.second_five_prime is not None or args.second_three_prime is not None):
        raise ValueError('The Total mode does not perform a second collapse')
    if any(v is not None and v < 0 for v in (params.margin, params.first_five_prime,
          params.first_three_prime, params.second_five_prime, params.second_three_prime)):
        raise ValueError('Endpoint tolerances and margin must be nonnegative')
    if args.pattern and not args.input_dir:
        raise ValueError('--pattern requires --input-dir')
    if args.skip_invalid and args.aggregated:
        raise ValueError('--skip-invalid applies only to raw GFF input')
    out = args.output_dir
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError(f'Choose a new or empty output directory: {out}')
    precursors = load_precursors(args.precursors, params.margin)
    if args.aggregated:
        aggregated = load_aggregates(args.aggregated, precursors, params.margin)
        manifest = [dict(file=str(args.aggregated), sha256=sha256(args.aggregated),
                         rows_scanned=len(aggregated), locus_predictions='', invalid_rows_skipped=0)]
    else:
        if args.input_dir:
            if not args.input_dir.is_dir():
                raise ValueError(f'Not an input directory: {args.input_dir}')
            patterns = args.pattern or ['*.gff', '*.gff3', '*.gff.gz', '*.gff3.gz']
            paths = [f for pat in patterns for f in args.input_dir.glob(pat) if f.is_file()]
        else:
            paths = args.inputs
        paths = sorted({p.resolve() for p in paths})
        if not paths or any(not p.is_file() for p in paths):
            raise ValueError('No readable input files, or an explicitly named input is missing')
        aggregated, manifest = aggregate_predictions(paths, precursors, params.margin, args.skip_invalid)
    final, filtered, first, second, summary = annotate(aggregated, precursors, params)
    named = name_fragments(final, precursors, args.name_map)
    out.mkdir(parents=True, exist_ok=True)
    fields = ['seqid', 'start', 'end', 'strand', 'precursor', 'length', 'score']
    group_fields = fields + ['member_count', 'member_coordinates', 'member_scores']
    write_tsv(out / 'aggregated_predictions.tsv',
              (fragment_record(f) for f in sorted(aggregated, key=lambda f: f.key)), fields)
    write_tsv(out / 'first_collapse_groups.tsv', first, group_fields + ['passes_length', 'passes_score', 'retained'])
    write_tsv(out / 'filtered_candidates.tsv', (fragment_record(f) for f in filtered), fields)
    if params.second_five_prime is not None:
        write_tsv(out / 'second_collapse_groups.tsv', second, group_fields)
    write_tsv(out / 'annotation.tsv', (fragment_record(f) | dict(name=name, id=uid)
              for f, name, uid in named), fields + ['name', 'id'])
    write_gff(out / 'annotation.gff3', precursors, named)
    if not args.aggregated:
        summary.insert(0, ('locus_predictions', sum(m['locus_predictions'] for m in manifest)))
    write_tsv(out / 'annotation_summary.tsv', (dict(stage=s, candidates=n) for s, n in summary), ['stage', 'candidates'])
    write_tsv(out / 'input_manifest.tsv', manifest, ['file', 'sha256', 'rows_scanned', 'locus_predictions', 'invalid_rows_skipped'])
    metadata = dict(parameters=vars(params) | {'min_score': score_text(params.min_score)},
                    input_kind='aggregated' if args.aggregated else 'FlaiMapper GFF',
                    precursors=dict(file=str(args.precursors), sha256=sha256(args.precursors)),
                    name_map=dict(file=str(args.name_map), sha256=sha256(args.name_map)) if args.name_map else None,
                    invalid_rows_skipped=sum(m['invalid_rows_skipped'] for m in manifest),
                    annotated_intervals=len(named))
    (out / 'run_parameters.json').write_text(json.dumps(metadata, indent=2) + '\n', encoding='utf-8')
    for stage, count in summary:
        print(f'{stage}: {count}')
    print(f'Annotated genomic intervals: {len(named)}\nOutput: {out / "annotation.gff3"}')
    if not named:
        print('Warning: no candidates satisfied the selection criteria.', file=sys.stderr)


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, InvalidOperation) as exc:
        sys.exit(f'Error: {exc}')
