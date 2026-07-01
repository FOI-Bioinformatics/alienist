"""Unit tests for the rank-aware NCBI taxonomy helper (no DIAMOND, no network).

Builds a tiny synthetic taxdump (nodes.dmp + names.dmp) covering two
Enterobacteriaceae genera and one eukaryote, and checks rank resolution and the
graded divergence used by the foreign call.
"""

import os

from alienist import taxonomy as tx


# taxid, parent, rank, name
_NODES = [
    (1, 1, 'no rank', 'root'),
    (2, 1, 'superkingdom', 'Bacteria'),
    (2759, 1, 'superkingdom', 'Eukaryota'),
    (543, 2, 'family', 'Enterobacteriaceae'),
    (561, 543, 'genus', 'Escherichia'),
    (562, 561, 'species', 'Escherichia coli'),
    (570, 543, 'genus', 'Klebsiella'),
    (573, 570, 'species', 'Klebsiella pneumoniae'),
    (6100, 2759, 'family', 'Aequoreidae'),
    (6101, 6100, 'genus', 'Aequorea'),
    (6102, 6101, 'species', 'Aequorea victoria'),
]


def _write_taxdump(d):
    with open(os.path.join(d, 'nodes.dmp'), 'w') as fo:
        for taxid, parent, rank, _ in _NODES:
            fo.write(f'{taxid}\t|\t{parent}\t|\t{rank}\t|\t\t|\n')
    with open(os.path.join(d, 'names.dmp'), 'w') as fo:
        for taxid, _, _, name in _NODES:
            fo.write(f'{taxid}\t|\t{name}\t|\t\t|\tscientific name\t|\n')


def _load(tmp_path):
    _write_taxdump(str(tmp_path))
    return tx.Taxonomy.load(str(tmp_path))


def test_rank_resolution(tmp_path):
    t = _load(tmp_path)
    assert t.name_at_rank(562, 'genus') == 'Escherichia'
    assert t.name_at_rank(562, 'family') == 'Enterobacteriaceae'
    assert t.name_at_rank(562, 'superkingdom') == 'Bacteria'
    assert t.rank_ancestor(562, 'species') == 562
    # a rank the lineage does not define
    assert t.name_at_rank(562, 'order') is None


def test_divergence_same_family_different_genus(tmp_path):
    t = _load(tmp_path)
    # E. coli vs K. pneumoniae: share a family, diverge at genus
    assert t.divergence_rank(562, 573) == 'genus'


def test_divergence_cross_kingdom(tmp_path):
    t = _load(tmp_path)
    # E. coli vs Aequorea victoria: diverge at the top
    assert t.divergence_rank(562, 6102) == 'superkingdom'


def test_divergence_identity_and_unknown(tmp_path):
    t = _load(tmp_path)
    assert t.divergence_rank(562, 562) == 'same'
    assert t.divergence_rank(562, 99999) is None


def test_common_rank(tmp_path):
    t = _load(tmp_path)
    # a single taxon resolves to its own finest rank
    assert t.common_rank([562]) == 'species'
    # two genera in one family resolve to family
    assert t.common_rank([562, 573]) == 'family'
    # a bacterium and a eukaryote share only the root -> no standard rank
    assert t.common_rank([562, 6102]) is None
    assert t.common_rank([99999]) is None


def test_lca_taxid(tmp_path):
    t = _load(tmp_path)
    assert t.lca_taxid([562, 573]) == 543          # Enterobacteriaceae
    assert t.lca_taxid([561, 562]) == 561           # Escherichia (genus is ancestor of the species)
    assert t.lca_taxid([562, 6102]) == 1            # root


def test_rank_at_least_as_coarse():
    assert tx.rank_at_least_as_coarse('family', 'family') is True
    assert tx.rank_at_least_as_coarse('superkingdom', 'family') is True
    assert tx.rank_at_least_as_coarse('genus', 'family') is False
    assert tx.rank_at_least_as_coarse('same', 'family') is False
    assert tx.rank_at_least_as_coarse(None, 'family') is False
