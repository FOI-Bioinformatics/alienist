"""Unit tests for the rank-aware NCBI taxonomy helper (no DIAMOND, no network).

Builds a tiny synthetic taxdump (nodes.dmp + names.dmp) covering two
Enterobacteriaceae genera and one eukaryote, and checks rank resolution and the
graded divergence used by the foreign call.
"""

from alienist import taxonomy as tx

from _synth import write_taxdump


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


def _load(tmp_path):
    write_taxdump(str(tmp_path), _NODES)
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


def _load_with_merged(tmp_path, merged='99999\t|\t562\t|\n'):
    write_taxdump(str(tmp_path), _NODES)
    (tmp_path / 'merged.dmp').write_text(merged)
    return tx.Taxonomy.load(str(tmp_path))


def test_retired_taxid_resolves_like_its_replacement(tmp_path):
    t = _load_with_merged(tmp_path)
    assert t.name_at_rank(99999, 'genus') == 'Escherichia'
    assert t.lineage_names(99999) == t.lineage_names(562)
    assert t.lineage_names(99999, drop_species=True) == t.lineage_names(562, drop_species=True)
    assert t.divergence_rank(99999, 573) == t.divergence_rank(562, 573) == 'genus'
    assert t.divergence_rank(99999, 562) == 'same'
    assert t.lca_taxid([99999, 573]) == 543
    assert t.common_rank([99999]) == 'species'


def test_retired_taxid_is_unknown_without_merged_dmp(tmp_path):
    t = _load(tmp_path)
    assert t.lineage_names(99999) == []
    assert t.divergence_rank(99999, 562) is None


def test_merged_dmp_does_not_override_a_current_node(tmp_path):
    t = _load_with_merged(tmp_path, merged='573\t|\t562\t|\n\n')
    assert t.name_at_rank(573, 'genus') == 'Klebsiella'


def test_merged_taxid_with_an_absent_replacement_is_harmless(tmp_path):
    t = _load_with_merged(tmp_path, merged='99999\t|\t88888\t|\n')
    assert t.lineage_names(99999) == []
    assert t.name_at_rank(99999, 'genus') is None
