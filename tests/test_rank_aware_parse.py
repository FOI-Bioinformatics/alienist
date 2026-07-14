"""Parse-level integration tests for the rank-aware foreign call and the
compositional anomaly scan (parse-only, deterministic, no DIAMOND).

These exercise the wiring added in the real-data improvement work:
  - --taxdump grades a foreign call by divergence rank (cross-kingdom -> foreign;
    within-family but GC-deviant -> suspect, not foreign)
  - --composition_scan writes a per-window .composition.tsv from the query FASTA
"""

import os

from _synth import Organism, InsertionCase, write_taxdump


# Host and donors, with taxids that match the synthetic taxdump below.
HOST = Organism('Francisella tularensis subsp. novicida', 401614,
                ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria', 'Thiotrichales', 'Francisellaceae', 'Francisella'])
# a different genus in the SAME family (within the family threshold -> not foreign)
SIBLING = Organism('Allofrancisella sp.', 999002,
                   ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria', 'Thiotrichales', 'Francisellaceae', 'Allofrancisella'])
# a eukaryote (cross-kingdom -> foreign)
EUK = Organism('Aequorea victoria', 6102,
               ['Eukaryota', 'Metazoa', 'Cnidaria', 'Hydrozoa', 'Aequoreidae', 'Aequorea'])

# taxid, parent, rank, name
TAXDUMP_NODES = [
    (1, 1, 'no rank', 'root'),
    (2, 1, 'superkingdom', 'Bacteria'),
    (1224, 2, 'phylum', 'Proteobacteria'),
    (1236, 1224, 'class', 'Gammaproteobacteria'),
    (72273, 1236, 'order', 'Thiotrichales'),
    (34064, 72273, 'family', 'Francisellaceae'),
    (262, 34064, 'genus', 'Francisella'),
    (401614, 262, 'species', 'Francisella tularensis subsp. novicida'),
    (999001, 34064, 'genus', 'Allofrancisella'),
    (999002, 999001, 'species', 'Allofrancisella sp.'),
    (2759, 1, 'superkingdom', 'Eukaryota'),
    (33208, 2759, 'kingdom', 'Metazoa'),
    (6073, 33208, 'phylum', 'Cnidaria'),
    (6100, 6073, 'family', 'Aequoreidae'),
    (6101, 6100, 'genus', 'Aequorea'),
    (6102, 6101, 'species', 'Aequorea victoria'),
]


def test_graded_foreign_cross_kingdom_and_suspect(tmp_path):
    taxdump = write_taxdump(str(tmp_path / 'taxdump'), TAXDUMP_NODES)
    case = InsertionCase()
    # cross-kingdom: eukaryotic donor in a bacterial host -> foreign
    case.add_insertion('ctg_xk', 'HOST1_FRA', HOST, 'GFP_EUK', EUK, host_gc=0.33, ins_gc=0.62)
    # within-family (different genus) but strongly GC-deviant -> suspect, not foreign
    case.add_insertion('ctg_sib', 'HOST2_FRA', HOST, 'SIB_DONOR', SIBLING,
                       host_gc=0.33, ins_gc=0.62, expect_foreign=False)
    out = case.run(str(tmp_path / 'run'),
                   extra_args=['--taxdump', taxdump, '--foreign_rank_threshold', 'family'])

    xk = out.insertion('GFP_EUK')
    assert xk is not None
    assert xk['divergence_rank'] == 'superkingdom'
    assert xk['foreign_insertion'] == 'True'
    assert xk['foreign_call'] == 'foreign'

    sib = out.insertion('SIB_DONOR')
    assert sib is not None
    assert sib['divergence_rank'] == 'genus'          # shares family, differs at genus
    assert sib['foreign_insertion'] == 'False'         # within the family threshold
    assert sib['foreign_call'] == 'suspect'            # GC-deviant -> flagged for review


# a donor whose taxid is ABSENT from the taxdump but whose family clearly differs
UNKNOWN_DONOR = Organism('Escherichia coli', 8888888,
                         ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria',
                          'Enterobacterales', 'Enterobacteriaceae', 'Escherichia'])


def test_taxdump_fails_open_on_unknown_taxid(tmp_path):
    # With a taxdump loaded, a donor taxid missing from it makes divergence_rank
    # return None. The call must fall back to the positional family comparison
    # (Enterobacteriaceae != Francisellaceae -> foreign) rather than failing closed
    # to 'native', so adding a taxdump never reduces sensitivity.
    taxdump = write_taxdump(str(tmp_path / 'taxdump'), TAXDUMP_NODES)
    case = InsertionCase()
    case.add_insertion('ctg_unk', 'HOST_FRA', HOST, 'ECO_DONOR', UNKNOWN_DONOR,
                       host_gc=0.33, ins_gc=0.62)
    out = case.run(str(tmp_path / 'run'),
                   extra_args=['--taxdump', taxdump, '--foreign_rank_threshold', 'family'])
    row = out.insertion('ECO_DONOR')
    assert row is not None
    assert row['divergence_rank'] == ''           # unknown taxid -> no rank
    assert row['foreign_insertion'] == 'True'      # positional fallback still fires
    assert row['foreign_call'] == 'foreign'


def test_rank_aware_family_genus_from_taxdump(tmp_path):
    taxdump = write_taxdump(str(tmp_path / 'taxdump'), TAXDUMP_NODES)
    case = InsertionCase()
    case.add_insertion('ctg', 'HOST_FRA', HOST, 'GFP_EUK', EUK, host_gc=0.33, ins_gc=0.62)
    out = case.run(str(tmp_path / 'run'), extra_args=['--taxdump', taxdump])
    row = out.insertion('GFP_EUK')
    # family/genus resolved by true rank
    assert row['ins_family'] == 'Aequoreidae' and row['ins_genus'] == 'Aequorea'
    assert row['target_family'] == 'Francisellaceae' and row['target_genus'] == 'Francisella'


def test_composition_scan_writes_windows(tmp_path):
    # a longer contig so the scan has enough windows to estimate a background
    case = InsertionCase()
    case.add_insertion('ctg', 'HOST_FRA', HOST, 'GFP_EUK', EUK, q0=3000, host_gc=0.33, ins_gc=0.70)
    out = case.run(str(tmp_path),
                   extra_args=['--composition_scan', '--composition_window', '500',
                               '--composition_step', '250'])
    assert out.composition, 'expected a non-empty .composition.tsv'
    cols = set(out.composition[0])
    assert {'contig', 'start', 'end', 'gc', 'score', 'anomalous', 'tier'} <= cols
