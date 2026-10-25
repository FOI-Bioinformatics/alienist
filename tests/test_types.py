"""The declared dict shapes must match the dicts the pipeline actually builds.

A TypedDict that has drifted from its producer is worse than no TypedDict: it
reads as documentation, it type-checks clean, and it describes something that
does not exist. Writing these by hand, I got `RegionFeature` wrong on the first
attempt -- the key is `donor_org`, not `donor_organism`, and two etype-specific
keys were missing entirely. So the shapes are pinned against real runtime dicts
rather than trusted.

These are annotations only: nothing in `alienist` constructs or validates them
at run time, and none of this can change pipeline behaviour.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(__file__))

import _synth
from alienist import parse
from alienist import regions as regions_module
from alienist import types as t


def test_diamond_hit_matches_what_parse_builds(tmp_path):
    """Every key parse.parse_diamond_hits writes is declared, and vice versa."""
    blast = tmp_path / 'aln.blast'
    blast.write_text('\t'.join(map(str, [
        'ctg1', 'sp|P1|HOSTP', 98.0, 40, 0, 0, 1, 120, 1, 40,
        1e-40, 150.0, '+', 'H' * 40, 'H' * 40])) + '\n')
    meta = tmp_path / 'meta.tsv'
    _synth.write_metadata(meta, [
        _synth.meta_row('HOSTP', 100, 'Escherichia coli', _synth.ECOLI_LINEAGE, 40)])

    out = tmp_path / 'out'
    assert parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out),
                       '-b', 'x', '--metadata_format', 'tsv']) == 0

    # rebuild the hit dict through the same reader parse.main uses
    ids = parse.collect_subject_ids(str(blast), False)
    data = parse.load_metadata(str(meta), 'tsv', ids)
    hits = parse.parse_diamond_hits(str(blast), data, False)
    assert hits, 'fixture produced no parsed hits'

    declared = set(t.DiamondHit.__annotations__)
    for hit in hits.values():
        assert set(hit) == declared, (
            f'DiamondHit drifted: missing {declared - set(hit)}, '
            f'undeclared {set(hit) - declared}')


def test_merged_region_matches_what_the_region_merger_returns():
    merged = regions_module.merge_feature_regions([
        {'contig': 'c1', 'start': 1, 'end': 10, 'etype': 'insertion'},
        {'contig': 'c1', 'start': 5, 'end': 20, 'etype': 'composition'}])
    assert merged
    declared = set(t.MergedRegion.__annotations__)
    for region in merged:
        assert set(region) == declared, (
            f'MergedRegion drifted: missing {declared - set(region)}, '
            f'undeclared {set(region) - declared}')


def _region_feature_producers():
    """Keys of every `region_features.append({...})` literal in parse.py.

    Read out of the source with `ast` rather than by triggering each producer
    from a fixture. parse builds these at five sites with different etypes, and
    no single fixture reaches all five -- a run that only plants an insertion
    sees one of them, so a fixture-driven check would silently cover a fifth of
    what it claims. The source is the thing that can drift, so the source is
    what gets read.
    """
    import ast

    def _is_region_features(target):
        # a local list, or the accumulator's attribute (`acc.region_features`)
        if isinstance(target, ast.Name):
            return target.id == 'region_features'
        return isinstance(target, ast.Attribute) and target.attr == 'region_features'

    src = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'alienist', 'parse.py')
    tree = ast.parse(open(src).read())
    found = []
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == 'append'
                and _is_region_features(node.func.value)):
            continue
        arg = node.args[0] if node.args else None
        if not isinstance(arg, ast.Dict):
            continue
        keys = {k.value for k in arg.keys if isinstance(k, ast.Constant)}
        found.append((node.lineno, keys))
    return found


def test_region_feature_declares_every_key_its_producers_write():
    producers = _region_feature_producers()
    assert len(producers) >= 5, f'expected the five known producers, found {len(producers)}'
    declared = set(t.RegionFeature.__annotations__)
    for lineno, keys in producers:
        undeclared = keys - declared
        assert not undeclared, (
            f'parse.py:{lineno} writes {sorted(undeclared)}, which RegionFeature '
            f'does not declare')
        assert {'contig', 'start', 'end', 'etype'} <= keys, \
            f'parse.py:{lineno} omits one of the always-present keys'


def test_region_feature_declares_no_key_nothing_writes():
    """The other drift direction: a declared key no producer sets is dead."""
    written = set()
    for _lineno, keys in _region_feature_producers():
        written |= keys
    unused = set(t.RegionFeature.__annotations__) - written
    assert not unused, f'RegionFeature declares {sorted(unused)}, which no producer writes'


def test_region_features_reaching_the_merger_are_declared(tmp_path, monkeypatch):
    """Runtime companion to the AST scan: what a real run emits is declared too.

    This fixture only plants an insertion, so it exercises one producer. Its
    value is that it checks the dicts as actually constructed, including any key
    added outside the literal.
    """
    seen = []
    real_merge = regions_module.merge_feature_regions

    def _capture(features, gap=0):
        seen.extend(features)
        return real_merge(features, gap=gap)

    monkeypatch.setattr(parse.regions_module, 'merge_feature_regions', _capture)

    case = _synth.InsertionCase()
    case.add_insertion('ctg1', 'HOSTP', _synth.Organism(
        'Francisella tularensis', 665, _synth.FRANCISELLA_LINEAGE.split(';')),
        'DONORP', _synth.Organism(
            'Escherichia coli', 562, _synth.ECOLI_LINEAGE.split(';')),
        host_gc=0.33, ins_gc=0.60)
    # run() writes the fixture but executes parse in a SUBPROCESS, where the
    # capture above cannot reach; re-run the same inputs in-process
    case.run(str(tmp_path))
    assert parse.main([
        '-i', str(tmp_path / 'aln.blast'), '-s', str(tmp_path / 'metadata.tsv'),
        '-o', str(tmp_path / 'out2'), '-b', 'ins', '--metadata_format', 'tsv',
        '--query', str(tmp_path / 'genome.fasta')]) == 0

    assert {f['etype'] for f in seen} == {'insertion'}, \
        'fixture coverage changed; update what this test claims to reach'
    declared = set(t.RegionFeature.__annotations__)
    for feat in seen:
        assert not set(feat) - declared, f'undeclared keys: {set(feat) - declared}'


def test_types_are_annotations_only():
    """Nothing here may be enforced at run time."""
    # TypedDicts construct as plain dicts and validate nothing
    empty = t.RegionFeature()
    assert empty == {}
    assert isinstance(t.MergedRegion(contig='c', start=1, end=2,
                                     etypes=[], features=[]), dict)
