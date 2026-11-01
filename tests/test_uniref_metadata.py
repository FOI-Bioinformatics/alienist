"""Tests for the UniRef -> TSV metadata helper.

These need no external tools: a tiny UniRef FASTA and a minimal NCBI taxdump
(nodes.dmp / names.dmp) are built in-test, and the produced TSV is checked for
correct ids, taxids, organisms, resolved lineages, and sequence lengths.
"""

import os
import sys
import subprocess

from alienist import uniref_metadata as um

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# minimal taxonomy: two lineages under Bacteria
# 1 root -> 2 Bacteria -> {1224 Proteobacteria -> 543 Enterobacteriaceae -> 561 Escherichia -> 562 E. coli}
#                         {1239 Firmicutes    -> 186817 Bacillaceae      -> 1386 Bacillus  -> 1428 B. thuringiensis}
_NODES = [
    (1, 1, 'no rank'),
    (2, 1, 'superkingdom'),
    (1224, 2, 'phylum'),
    (543, 1224, 'family'),
    (561, 543, 'genus'),
    (562, 561, 'species'),
    (1239, 2, 'phylum'),
    (186817, 1239, 'family'),
    (1386, 186817, 'genus'),
    (1428, 1386, 'species'),
]
_NAMES = {
    1: 'root', 2: 'Bacteria', 1224: 'Proteobacteria', 543: 'Enterobacteriaceae',
    561: 'Escherichia', 562: 'Escherichia coli', 1239: 'Firmicutes',
    186817: 'Bacillaceae', 1386: 'Bacillus', 1428: 'Bacillus thuringiensis',
}


def _write_taxdump(d):
    with open(os.path.join(d, 'nodes.dmp'), 'w') as f:
        for taxid, parent, rank in _NODES:
            f.write(f'{taxid}\t|\t{parent}\t|\t{rank}\t|\n')
    with open(os.path.join(d, 'names.dmp'), 'w') as f:
        for taxid, name in _NAMES.items():
            f.write(f'{taxid}\t|\t{name}\t|\t\t|\tscientific name\t|\n')
            # an extra non-scientific name that must be ignored
            f.write(f'{taxid}\t|\t{name} synonym\t|\t\t|\tsynonym\t|\n')


def _write_uniref(path):
    with open(path, 'w') as f:
        f.write('>UniRef90_TEST1 Host protein n=5 Tax=Escherichia coli TaxID=562 RepID=AAA_ECOLI\n')
        f.write('M' + 'A' * 79 + '\n')                  # length 80
        f.write('>UniRef90_TEST2 Foreign protein n=3 Tax=Bacillus thuringiensis TaxID=1428 RepID=BBB_BACTH\n')
        f.write('M' + 'C' * 39 + '\n')                  # length 40


def test_header_parser():
    meta = um.parse_uniref_header('UniRef90_P99999 Cytochrome c n=1322 Tax=Eukaryota TaxID=2759 RepID=CYC_HUMAN')
    assert meta == {'id': 'UniRef90_P99999', 'organism': 'Eukaryota', 'taxid': 2759,
                    'description': 'Cytochrome c'}


def test_header_parser_empty_taxid():
    meta = um.parse_uniref_header('UniRef50_X n=1 Tax=unclassified TaxID= RepID=Y')
    assert meta['taxid'] == 0


def test_lineage_resolution(tmp_path):
    taxdir = str(tmp_path)
    _write_taxdump(taxdir)
    parent, names = um.load_taxonomy(taxdir)
    lineage = um.lineage_for(562, parent, names)
    # legacy two-map call: no ranks known, so root is trimmed and the leaf kept
    assert lineage == ['Bacteria', 'Proteobacteria', 'Enterobacteriaceae', 'Escherichia', 'Escherichia coli']


def test_lineage_follows_the_uniprot_oc_convention_with_ranks(tmp_path):
    """With ranks the species and everything below it are dropped, so the lineage
    ends at the genus like a UniProt OC line and parse's positional rule
    (family = lineage[-2], genus = lineage[-1]) reads the right ranks. A
    leaf-inclusive lineage put the species in the genus slot."""
    from alienist import taxonomy as tm
    taxdir = str(tmp_path)
    _write_taxdump(taxdir)
    tax = tm.Taxonomy.load(taxdir)
    assert um.lineage_for(562, tax.parent, tax.names, tax.rank) == \
        ['Bacteria', 'Proteobacteria', 'Enterobacteriaceae', 'Escherichia']
    # a cluster whose common taxon is above species level is unaffected
    assert um.lineage_for(543, tax.parent, tax.names, tax.rank) == \
        ['Bacteria', 'Proteobacteria', 'Enterobacteriaceae']
    # rank-resolved labels: '' above the rank
    assert um.rank_labels(562, tax) == ('Enterobacteriaceae', 'Escherichia')
    assert um.rank_labels(543, tax) == ('Enterobacteriaceae', '')
    assert um.rank_labels(1224, tax) == ('', '')


def test_end_to_end_tsv(tmp_path):
    work = str(tmp_path)
    taxdir = os.path.join(work, 'taxdump')
    os.makedirs(taxdir)
    _write_taxdump(taxdir)
    fasta = os.path.join(work, 'uniref.fasta')
    _write_uniref(fasta)
    out_tsv = os.path.join(work, 'meta.tsv')

    r = subprocess.run(
        [sys.executable, '-m', 'alienist.uniref_metadata', '-i', fasta, '-o', out_tsv, '--taxdump', taxdir],
        cwd=REPO_ROOT, capture_output=True, text=True)
    assert r.returncode == 0, f'failed:\n{r.stderr}'

    lines = open(out_tsv).read().strip().splitlines()
    assert lines[0].split('\t') == ['id', 'taxonomy_id', 'organism', 'organism_classification',
                                    'sequence_length', 'protein_name', 'family', 'genus']
    rows = {ln.split('\t')[0]: ln.split('\t') for ln in lines[1:]}

    t1 = rows['UniRef90_TEST1']
    assert t1[1] == '562'
    assert t1[2] == 'Escherichia coli'
    # OC-line convention: ends at the genus, species dropped
    assert t1[3] == 'Bacteria;Proteobacteria;Enterobacteriaceae;Escherichia'
    assert t1[4] == '80'
    assert t1[6:8] == ['Enterobacteriaceae', 'Escherichia']

    t2 = rows['UniRef90_TEST2']
    assert t2[1] == '1428'
    assert t2[3] == 'Bacteria;Firmicutes;Bacillaceae;Bacillus'
    assert t2[4] == '40'
    assert t2[6:8] == ['Bacillaceae', 'Bacillus']


def test_tsv_rank_columns_reach_parse_and_an_unresolved_family_is_not_foreign(tmp_path):
    """End to end into parse: the family/genus columns beat the positional guess,
    and a cluster resolved only above the family (UniRef50) is 'no_fam', which
    never counts as a family mismatch."""
    from alienist import parse
    work = str(tmp_path)
    tsv = os.path.join(work, 'meta.tsv')
    with open(tsv, 'w') as f:
        f.write('\t'.join(['id', 'taxonomy_id', 'organism', 'organism_classification',
                           'sequence_length', 'protein_name', 'family', 'genus']) + '\n')
        # species-level cluster: lineage ends at genus, ranks resolved
        f.write('\t'.join(['C1', '562', 'Escherichia coli',
                           'Bacteria;Proteobacteria;Enterobacteriaceae;Escherichia', '80', 'p',
                           'Enterobacteriaceae', 'Escherichia']) + '\n')
        # phylum-level cluster: no family, no genus
        f.write('\t'.join(['C2', '1224', 'Proteobacteria',
                           'Bacteria;Proteobacteria', '90', 'q', '', '']) + '\n')
    data = parse._load_metadata_tsv(tsv, {'C1', 'C2'})
    assert data['C1']['rank_family'] == 'Enterobacteriaceae'
    assert data['C2']['rank_family'] == '' and data['C2']['rank_genus'] == ''
    ctx = parse.ParseContext(hits={}, identity_key='ident_protein', expected_ident=90,
                             min_donor_ident=90, lca_margin=2.0,
                             taxids_sID_entry={562: data['C1'], 1224: data['C2']},
                             taxids_numBP_tot={}, taxid2organism={})
    assert parse.get_family_genus_from_taxids_input(ctx, 562, input_is_single=True) == \
        ('Enterobacteriaceae', 'Escherichia')
    # the positional rule would have said family='Bacteria', genus='Proteobacteria'
    assert parse.get_family_genus_from_taxids_input(ctx, 1224, input_is_single=True) == \
        (parse.UNRESOLVED_FAMILY, parse.UNRESOLVED_GENUS)
    assert not parse.families_differ(parse.UNRESOLVED_FAMILY, 'Enterobacteriaceae')
    assert parse.families_differ('Bacillaceae', 'Enterobacteriaceae')


def test_without_taxdump_leaves_the_lineage_unresolved(tmp_path):
    work = str(tmp_path)
    fasta = os.path.join(work, 'uniref.fasta')
    _write_uniref(fasta)
    out_tsv = os.path.join(work, 'meta.tsv')

    r = subprocess.run(
        [sys.executable, '-m', 'alienist.uniref_metadata', '-i', fasta, '-o', out_tsv],
        cwd=REPO_ROOT, capture_output=True, text=True)
    assert r.returncode == 0, f'failed:\n{r.stderr}'

    lines = open(out_tsv).read().strip().splitlines()
    rows = {ln.split('\t')[0]: ln.split('\t') for ln in lines[1:]}
    # audit 2026-11-01 H6: the lineage is unknown, written empty, and the rank
    # columns are present but blank. It used to be [organism], which parse read
    # positionally as a family: every organism name its own family.
    header = lines[0].split('\t')
    assert header[-2:] == ['family', 'genus']
    assert rows['UniRef90_TEST1'][2] == 'Escherichia coli'
    assert rows['UniRef90_TEST1'][3] == ''
    assert rows['UniRef90_TEST1'][6:8] == ['', '']


def test_strains_of_one_species_are_not_two_families_without_a_taxdump(tmp_path):
    """H6 end to end: UniRef metadata built without a taxdump made E. coli and
    E. coli K-12 two "families", so the contig was an organism conflict and the
    host's own strain a confident foreign donor."""
    import _synth
    host = _synth.Organism('Escherichia coli', 562, [])
    strain = _synth.Organism('Escherichia coli str. K-12 substr. MG1655', 511145, [])
    case = _synth.InsertionCase()
    case.add_insertion('ctg1', 'UniRef90_HOST', host, 'UniRef90_STRAIN', strain, host_gc=0.5, ins_gc=0.5)
    case.rank_labels = {'UniRef90_HOST': ('', ''), 'UniRef90_STRAIN': ('', '')}
    out = case.run(str(tmp_path))
    row = out.insertion('UniRef90_STRAIN')
    assert row['foreign_insertion'] == 'False', row
    assert not out.conflicts, out.conflicts


# ---- pipeline audit 2026-11-01, H2/H3: unresolved families ------------------

def _ecoli():
    import _synth
    return _synth.Organism('Escherichia coli', 562,
                           ['Bacteria', 'Pseudomonadota', 'Gammaproteobacteria', 'Enterobacterales',
                            'Enterobacteriaceae', 'Escherichia'])


def _run_uniref_insertion(tmp_path, donor_lineage, donor_name):
    import _synth
    host = _ecoli()
    donor = _synth.Organism(donor_name, 91061, donor_lineage)
    case = _synth.InsertionCase()
    case.add_insertion('ctg1', 'HOST_ECOLI', host, 'UniRef50_DONOR', donor, host_gc=0.5, ins_gc=0.5)
    # UniRef metadata: the host resolved by rank, the donor cluster only above family
    case.rank_labels = {'HOST_ECOLI': ('Enterobacteriaceae', 'Escherichia'),
                        'UniRef50_DONOR': ('', '')}
    out = case.run(str(tmp_path))
    return out.insertion('UniRef50_DONOR'), out


def test_a_donor_resolved_above_family_that_diverges_is_still_foreign(tmp_path):
    """H2: PR #81 made an unresolved family never count as a mismatch, so a
    cluster resolved only to the class Bacilli inside an E. coli gene -- a split
    at the phylum -- was called native and dropped from the foreign regions."""
    row, out = _run_uniref_insertion(tmp_path, ['Bacteria', 'Bacillota', 'Bacilli'], 'Bacilli')
    assert row['ins_family'] == 'no_fam'
    assert row['foreign_insertion'] == 'True' and row['foreign_call'] == 'foreign', row
    import csv, os
    regions = list(csv.DictReader(open(os.path.join(out.dir, f'{out.base}.foreign_regions.tsv')),
                                  delimiter='\t'))
    assert any('insertion' in r['evidence_types'] for r in regions), regions


def test_a_donor_resolved_only_to_an_ancestor_of_the_host_is_not_foreign(tmp_path):
    """The case the placeholder rule exists for: a class-level cluster above the
    host's own lineage may be the host's family, unresolved."""
    row, _ = _run_uniref_insertion(
        tmp_path, ['Bacteria', 'Pseudomonadota', 'Gammaproteobacteria'], 'Gammaproteobacteria')
    assert row['foreign_insertion'] == 'False', row
    assert row['taxonomic_distance'] == ''


def test_families_differ_uses_lineage_when_a_family_is_unresolved():
    from alienist import parse
    host = _ecoli().lineage
    assert parse.families_differ('Bacillaceae', 'Enterobacteriaceae')
    assert not parse.families_differ('no_fam', 'Enterobacteriaceae')               # no lineage: no evidence
    assert parse.families_differ('no_fam', 'Enterobacteriaceae',
                                 ['Bacteria', 'Bacillota', 'Bacilli'], host)        # diverges at phylum
    assert not parse.families_differ('no_fam', 'Enterobacteriaceae', host[:3], host)  # an ancestor


def test_genome_family_is_never_the_unresolved_placeholder():
    """H3: in a UniRef50 run the placeholder pooled enough clusters to outweigh
    the host family, became the genome family, and switched whole-contig
    detection off."""
    import types
    from alienist import parse
    host = _ecoli().lineage
    bac = ['Bacteria', 'Bacillota', 'Bacilli', 'Bacillales', 'Bacillaceae', 'Bacillus']
    outputs = types.SimpleNamespace(
        genome_family_numBP={'no_fam': 2_600_000, 'Enterobacteriaceae': 2_400_000, 'Bacillaceae': 60_000},
        genome_family_lineage={'no_fam': host[:2], 'Enterobacteriaceae': host, 'Bacillaceae': bac},
        ctg_host_info={'chrom': {'family': 'Enterobacteriaceae', 'confidence': 'high',
                                 'lineage': host, 'numBP': 2_400_000},
                       'contam': {'family': 'Bacillaceae', 'confidence': 'high',
                                  'lineage': bac, 'numBP': 60_000},
                       'cluster': {'family': 'no_fam', 'confidence': 'high',
                                   'lineage': ['Bacteria', 'Bacillota', 'Bacilli'], 'numBP': 9_000}},
        ctg_extent={'chrom': (1, 2_400_000), 'contam': (1, 60_000), 'cluster': (1, 9_000)})
    features = []
    parse.add_foreign_contig_features(features, outputs)
    flagged = {f['contig']: f['host_family'] for f in features}
    assert flagged == {'contam': 'Enterobacteriaceae', 'cluster': 'Enterobacteriaceae'}, flagged


def test_a_gz_output_is_written_gzip(tmp_path):
    """Audit 2026-11-01 M3: -o meta.tsv.gz wrote plain text, and parse, which
    decompresses by the name, failed with BadGzipFile."""
    import gzip
    fasta = os.path.join(str(tmp_path), 'uniref.fasta')
    _write_uniref(fasta)
    out = os.path.join(str(tmp_path), 'meta.tsv.gz')
    r = subprocess.run([sys.executable, '-m', 'alienist.uniref_metadata', '-i', fasta, '-o', out],
                       cwd=REPO_ROOT, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert gzip.open(out, 'rt').readline().startswith('id\ttaxonomy_id')
