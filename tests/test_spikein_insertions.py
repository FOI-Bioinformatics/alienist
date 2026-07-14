"""Spike-in scenario suite — foreign-insertion cases (parse-only, deterministic).

These use a hand-built gapped DIAMOND alignment (see _synth.InsertionCase) so the
insertion is detected deterministically, independent of DIAMOND's gapping
heuristics. No `diamond` binary needed -> they run everywhere in CI.

Categories: A0 flagship (AMPC-like), B (engineered marker, transposon),
C (engineered-vs-HGT, same-family paralog), D (reverse strand, multiple, negative
GC deviation).
"""

from _synth import Organism, InsertionCase

FRA = Organism('Francisella tularensis subsp. novicida', 401614,
               ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria', 'Thiotrichales', 'Francisellaceae', 'Francisella'])
ECO = Organism('Escherichia coli K12', 83333,
               ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria', 'Enterobacterales', 'Enterobacteriaceae', 'Escherichia'])
BAC = Organism('Bacillus thuringiensis', 1428,
               ['Bacteria', 'Firmicutes', 'Bacilli', 'Bacillales', 'Bacillaceae', 'Bacillus'])
STA = Organism('Staphylococcus aureus', 1280,
               ['Bacteria', 'Firmicutes', 'Bacilli', 'Bacillales', 'Staphylococcaceae', 'Staphylococcus'])
# a Francisella paralog organism (same family/genus as the host)
FRA2 = Organism('Francisella tularensis subsp. holarctica', 119857,
                ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria', 'Thiotrichales', 'Francisellaceae', 'Francisella'])


def test_A0_flagship_ampc_like_insertion(tmp_path):
    # E. coli resistance gene inserted into a Francisella gene, GC-deviant
    case = InsertionCase()
    case.add_insertion('ctg018', 'SECA_FRA', FRA, 'AMPC_ECO', ECO, host_gc=0.33, ins_gc=0.55)
    out = case.run(str(tmp_path))
    row = out.insertion('AMPC_ECO')
    assert row is not None and row['foreign_insertion'] == 'True'
    assert row['ins_site'] == 'SECA_FRA'
    assert row['ins_family'] == 'Enterobacteriaceae' and row['target_family'] == 'Francisellaceae'
    assert float(row['gc_deviation']) > 0.1
    assert 'Foreign insertions detected: 1' in out.summary


def test_B1_engineered_marker_high_confidence(tmp_path):
    case = InsertionCase()
    case.add_insertion('ctg', 'GYRA_FRA', FRA, 'KANR_MARKER', STA, host_gc=0.32, ins_gc=0.65)
    out = case.run(str(tmp_path))
    row = out.insertion('KANR_MARKER')
    assert row is not None and row['foreign_insertion'] == 'True'
    assert row['call'] == 'high', f'engineered marker should be high confidence: {row}'


def test_B2_transposon_insertion(tmp_path):
    case = InsertionCase()
    case.add_insertion('ctg', 'RPOB_FRA', FRA, 'TNPA_IS', ECO)
    out = case.run(str(tmp_path))
    row = out.insertion('TNPA_IS')
    assert row is not None and row['foreign_insertion'] == 'True'
    assert row['ins_site'] == 'RPOB_FRA'


def test_C1_engineered_ranks_above_ancient_hgt(tmp_path):
    # two cross-family inserts: GC-deviant (engineered) vs GC-matched (ameliorated HGT)
    case = InsertionCase()
    case.add_insertion('ctg_eng', 'HOSTE_FRA', FRA, 'ENG_ECO', ECO, host_gc=0.33, ins_gc=0.65)
    case.add_insertion('ctg_hgt', 'HOSTH_FRA', FRA, 'HGT_ECO', ECO, host_gc=0.33, ins_gc=0.33)
    out = case.run(str(tmp_path))
    eng, hgt = out.insertion('ENG_ECO'), out.insertion('HGT_ECO')
    assert eng and hgt
    assert eng['foreign_insertion'] == 'True' and hgt['foreign_insertion'] == 'True'
    assert float(eng['confidence']) > float(hgt['confidence']), (eng['confidence'], hgt['confidence'])
    assert abs(float(eng['gc_deviation'])) > abs(float(hgt['gc_deviation']))


def test_C2_same_family_paralog_not_foreign(tmp_path):
    # a Francisella paralog inserted into a Francisella gene: identified, NOT foreign
    case = InsertionCase()
    case.add_insertion('ctg', 'GENE_FRA', FRA, 'PARALOG_FRA', FRA2, expect_foreign=False)
    out = case.run(str(tmp_path))
    row = out.insertion('PARALOG_FRA')
    assert row is not None, 'paralog insertion should still be identified'
    assert row['foreign_insertion'] == 'False', 'same-family paralog must not be flagged foreign'
    assert out.foreign() == []


def test_D1_reverse_strand_insertion(tmp_path):
    case = InsertionCase()
    case.add_insertion('ctg', 'HOSTR_FRA', FRA, 'REV_ECO', ECO, strand='-')
    out = case.run(str(tmp_path))
    row = out.insertion('REV_ECO')
    assert row is not None and row['foreign_insertion'] == 'True', 'reverse-strand insert not detected'


def test_D1b_reverse_strand_insertion_gc_extracted_at_correct_locus(tmp_path):
    # A minus-strand donor insertion with a distinctly GC-rich insert. The insert
    # region GC must be recovered from the drift-free content coordinates (the query
    # FASTA locus), so gc_deviation is clearly positive -- a wrong window would read
    # the host background and give ~0.
    case = InsertionCase()
    case.add_insertion('ctg', 'HOSTR_FRA', FRA, 'REV_ECO', ECO,
                       strand='-', host_gc=0.30, ins_gc=0.62)
    out = case.run(str(tmp_path))
    row = out.insertion('REV_ECO')
    assert row is not None and row['foreign_insertion'] == 'True'
    assert float(row['gc_deviation']) > 0.15, f'gc_deviation not recovered: {row["gc_deviation"]}'


def test_D2_multiple_insertions_one_contig(tmp_path):
    case = InsertionCase()
    case.add_insertion('ctg', 'H1_FRA', FRA, 'F1_ECO', ECO, q0=1, ins_gc=0.55)
    case.add_insertion('ctg', 'H2_FRA', FRA, 'F2_BAC', BAC, q0=600, ins_gc=0.55)
    out = case.run(str(tmp_path))
    names = {r['ins_name'] for r in out.foreign()}
    assert 'F1_ECO' in names and 'F2_BAC' in names, f'expected both insertions: {names}'


def test_D3_negative_gc_deviation(tmp_path):
    # GC-rich host, GC-poor donor -> negative gc_deviation, still detected & foreign
    case = InsertionCase()
    case.add_insertion('ctg', 'HOSTG_FRA', FRA, 'LOWGC_ECO', ECO, host_gc=0.62, ins_gc=0.30)
    out = case.run(str(tmp_path))
    row = out.insertion('LOWGC_ECO')
    assert row is not None and row['foreign_insertion'] == 'True'
    assert float(row['gc_deviation']) < 0, f'expected negative GC deviation: {row["gc_deviation"]}'
