"""Unit tests for the synthetic-sequence primitives in _synth (no DIAMOND needed)."""

import _synth


def _translate(dna):
    table = {}
    for aa, codons in _synth._CODONS.items():
        for c in codons:
            table[c] = aa
    return ''.join(table[dna[i:i+3]] for i in range(0, len(dna), 3))


def test_make_protein_deterministic_and_starts_with_m():
    p1 = _synth.make_protein(42, 50)
    p2 = _synth.make_protein(42, 50)
    assert p1 == p2 and p1[0] == 'M' and len(p1) == 51


def test_back_translate_default_preserves_protein():
    prot = _synth.make_protein(7, 60)
    dna = _synth.back_translate(prot)
    assert len(dna) == len(prot) * 3
    assert _translate(dna) == prot


def test_back_translate_gc_control_preserves_protein_and_shifts_gc():
    prot = _synth.make_protein(123, 80)
    low = _synth.back_translate(prot, target_gc=0.1)
    high = _synth.back_translate(prot, target_gc=0.9)
    # protein identity preserved at both extremes
    assert _translate(low) == prot and _translate(high) == prot
    # GC content is actually biased in the requested direction
    assert _synth._gc(high) > _synth._gc(low) + 0.2


def test_random_dna_targets_gc_and_is_deterministic():
    a = _synth.random_dna(5, 600, gc=0.7)
    b = _synth.random_dna(5, 600, gc=0.7)
    assert a == b and len(a) == 600
    assert abs(_synth._gc(a) - 0.7) < 0.06
    assert set(a) <= set('ACGT')


def test_revcomp():
    assert _synth.revcomp('ATGC') == 'GCAT'
    seq = _synth.random_dna(9, 99)
    assert _synth.revcomp(_synth.revcomp(seq)) == seq


def test_mutate_diverges_and_is_deterministic():
    prot = _synth.make_protein(1, 100)
    m1 = _synth.mutate(prot, 40, 7)
    m2 = _synth.mutate(prot, 40, 7)
    assert m1 == m2 and m1[0] == 'M'
    ident = sum(a == b for a, b in zip(prot, m1)) / len(prot)
    assert 0.4 < ident < 0.8  # roughly ~60% identity at 40% mutation


def test_organism_family_is_second_to_last_lineage_rank():
    org = _synth.Organism('E. coli', 562, ['Bacteria', 'Proteobacteria', 'Enterobacteriaceae', 'Escherichia'])
    assert org.family == 'Enterobacteriaceae'
