"""Whole-contig (genome-level) foreign detection: a contig whose confidently
assigned dominant family differs from the genome's dominant family is flagged as
a foreign region even though it has no intra-contig conflict. Parse-only, no DIAMOND.
"""

from _synth import Organism, InsertionCase


FRANC = ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria', 'Thiotrichales',
         'Francisellaceae', 'Francisella']
BACILLUS = ['Bacteria', 'Firmicutes', 'Bacilli', 'Bacillales', 'Bacillaceae', 'Bacillus']

HOST = Organism('Francisella tularensis', 263, FRANC)
FOREIGN = Organism('Bacillus anthracis', 1392, BACILLUS)


def test_foreign_contig_is_flagged(tmp_path):
    case = InsertionCase()
    # three contigs of the host family dominate the genome
    case.add_host_contig('ctg_host1', 'FRA1', HOST)
    case.add_host_contig('ctg_host2', 'FRA2', HOST)
    case.add_host_contig('ctg_host3', 'FRA3', HOST)
    # one contig entirely of a different family -> a foreign contig
    case.add_host_contig('ctg_foreign', 'BAC1', FOREIGN)
    out = case.run(str(tmp_path))

    fr = out.foreign_regions
    assert fr, 'expected foreign_regions output'
    fc = [r for r in fr if r['contig'] == 'ctg_foreign' and 'foreign_contig' in r['evidence_types']]
    assert fc, f'foreign contig not flagged: {[dict(r) for r in fr]}'
    r = fc[0]
    assert r['top_donor_family'] == 'Bacillaceae'
    assert r['host_family'] == 'Francisellaceae'   # the genome-level dominant family
    assert float(r['taxonomic_distance']) > 0

    # host contigs are NOT flagged as foreign contigs
    host_fc = [r for r in fr if r['contig'].startswith('ctg_host')
               and 'foreign_contig' in r['evidence_types']]
    assert not host_fc, f'host contig wrongly flagged: {host_fc}'
