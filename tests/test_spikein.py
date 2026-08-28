"""Spike-in scenario suite — genome-structure cases (real DIAMOND, gated).

These cases exercise the full build->align->parse pipeline on small synthetic
genomes where the alignment does not depend on DIAMOND gapping across an insert
(they align plain genes), so they are deterministic. Insertion-detection cases —
which need a precise gapped alignment — live in test_spikein_insertions.py and
use a hand-built alignment instead (DIAMOND's identity through a synthetic gap is
sequence-dependent and would make those flaky).

Categories here: A (negative control, contamination, recombination conflict),
C3 (non-coding blind spot).
"""

import pytest

import _synth
from _synth import Organism, SpikeCase, make_protein, back_translate, random_dna

pytestmark = [pytest.mark.diamond, pytest.mark.skipif(not _synth.diamond_available(),
                                reason='diamond binary not available on PATH')]

FRA = Organism('Francisella tularensis subsp. novicida', 401614,
               ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria', 'Thiotrichales', 'Francisellaceae', 'Francisella'])
ECO = Organism('Escherichia coli K12', 83333,
               ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria', 'Enterobacterales', 'Enterobacteriaceae', 'Escherichia'])
BAC = Organism('Bacillus thuringiensis', 1428,
               ['Bacteria', 'Firmicutes', 'Bacilli', 'Bacillales', 'Bacillaceae', 'Bacillus'])


def test_A1_negative_control_clean_isolate(tmp_path):
    case = SpikeCase()
    for ci in range(3):
        segs = []
        for gi in range(3):
            prot = make_protein(1000 + ci * 10 + gi, 200)
            case.add_protein(f'HOST_{ci}_{gi}', prot, FRA)
            segs.append(back_translate(prot))
            segs.append(random_dna(5000 + ci * 10 + gi, 150, gc=0.33))
        case.add_contig(f'ctg{ci}', ''.join(segs))

    out = case.run(str(tmp_path))
    assert out.foreign() == [], f'clean isolate should have no foreign insertions: {out.foreign()}'
    assert out.conflicts == [], f'clean isolate should have no conflicts: {out.conflicts}'
    assert any('Francisella' in o for o in out.organisms())
    assert 'Foreign insertions detected: 0' in out.summary


def test_A2_cross_organism_contamination(tmp_path):
    case = SpikeCase()
    for ci in range(2):
        segs = [back_translate(make_protein(2000 + ci * 10 + gi, 220)) for gi in range(3)]
        for gi in range(3):
            case.add_protein(f'HOST_{ci}_{gi}', make_protein(2000 + ci * 10 + gi, 220), FRA)
        case.add_contig(f'host_ctg{ci}', ''.join(segs))
    # one contig entirely from a contaminant organism
    segs = []
    for gi in range(2):
        prot = make_protein(2500 + gi, 200)
        case.add_protein(f'CONTAM_{gi}', prot, ECO)
        segs.append(back_translate(prot))
    case.add_contig('contaminant_ctg', ''.join(segs))

    out = case.run(str(tmp_path))
    orgs = out.organisms()
    assert any('Francisella' in o for o in orgs), orgs
    assert any('Escherichia' in o for o in orgs), f'contaminant organism not reported: {orgs}'
    contam = [r for r in out.query if r['query'] == 'contaminant_ctg']
    assert contam and any('Escherichia' in r['name'] for r in contam)


def test_A3_recombination_is_an_organism_conflict(tmp_path):
    """A foreign gene block recombined into a separate region of a host contig wins
    its own range -> the contig is flagged as an organism conflict (the synthetic
    analogue of the example_data Cry-in-Francisella event)."""
    case = SpikeCase()
    segs = []
    # three Francisella genes then two Bacillus genes (default codons -> clean ~100%
    # self-alignment, so both organisms win their regions -> conflict)
    for gi in range(3):
        prot = make_protein(3100 + gi, 240)
        case.add_protein(f'FRA_R_{gi}', prot, FRA)
        segs.append(back_translate(prot))
    for gi in range(2):
        prot = make_protein(3200 + gi, 240)
        case.add_protein(f'CRY_BAC_{gi}', prot, BAC)
        segs.append(back_translate(prot))
    case.add_contig('ctg_recomb', ''.join(segs))

    out = case.run(str(tmp_path))
    rows = [r for r in out.conflicts if r['ctg'] == 'ctg_recomb']
    assert rows, f'expected a conflict on the recombined contig: {out.conflicts}'
    fams = rows[0]['families_numBPs_uniq']
    assert 'Francisellaceae' in fams and 'Bacillaceae' in fams, fams


def test_C3_noncoding_intergenic_insert_is_blind_spot(tmp_path):
    """A non-coding insert in an intergenic region (no host protein spans it):
    Alienist is protein-coding only, so it must report nothing there."""
    case = SpikeCase()
    g1 = make_protein(7101, 200)
    g2 = make_protein(7102, 200)
    case.add_protein('GENE1_FRA', g1, FRA)
    case.add_protein('GENE2_FRA', g2, FRA)
    noncoding = random_dna(7777, 600, gc=0.6)   # the foreign non-coding element
    case.add_contig('ctg', back_translate(g1) + random_dna(7000, 120, 0.33)
                    + noncoding + random_dna(7001, 120, 0.33) + back_translate(g2))

    out = case.run(str(tmp_path))
    assert out.foreign() == [], f'non-coding intergenic insert must be a blind spot: {out.foreign()}'
    assert any('Francisella' in o for o in out.organisms())
