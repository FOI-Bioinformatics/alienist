#!/usr/bin/env python3
"""Assemble the foreign-region calibration benchmark (reproducible recipe).

Builds a scenario-spanning benchmark of small real datasets plus semi-synthetic
engineered cases, each a case directory with a genome FASTA and a `truth.json`
(the `{"insertions": [...]}` shape `alienist calibrate` reads). After building,
run `align`+`parse` per case and then `alienist calibrate --write_calibration`.

Truth provenance
----------------
- Real genomic-island positives come from the **IslandPick** curated reference set
  (comparative genomics) in IslandViewer 4:
  https://www.pathogenomics.sfu.ca/islandviewer/download/  (file
  datasets/all_gis_islandpick_iv4.csv.tar.gz). IslandPick is high-precision /
  low-recall: regions outside its GIs are treated as negatives, so a real but
  uncatalogued island counts as a false positive (benchmark incompleteness — a
  known limitation, documented rather than hidden).
- The engineered *Francisella* case reuses the shipped `example_data` (documented
  AMPC + Bacillus Cry loci).
- The CRISPR case plants the real *S. pyogenes* Cas9 protein (UniProt Q99ZW2) CDS
  into a clean *E. coli* MG1655 slice — an exact-truth modern genome-editing signature.

Requirements: `efetch` (NCBI EDirect), `curl`, network. Genomes/DB are large and
are written under an untracked working directory (default ~/alienist_bench), never
committed.

Usage:
    python tests/eval/build_region_benchmark.py --work ~/alienist_bench
    # then, per case dir:  align --tile 50000 ... ; parse --query --composition_scan ...
    # then:  alienist calibrate --benchmark_dir ~/alienist_bench/cases --write_calibration
"""

import argparse
import csv
import json
import os
import subprocess
import sys
import tarfile

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# IslandPick reference-GI genomes: NCBI accession -> (case name, description)
ISLANDPICK_GENOMES = {
    'NC_003197.2': ('salmonella_lt2', 'Salmonella enterica Typhimurium LT2 (SPIs + islands)'),
    'NC_000913.3': ('ecoli_mg1655',   'E. coli K-12 MG1655 (cryptic prophages)'),
    'NC_002695.2': ('ecoli_sakai',    'E. coli O157:H7 Sakai (O-islands / prophages)'),
}
ISLANDPICK_URL = ('https://www.pathogenomics.sfu.ca/islandviewer/download/'
                  'datasets/all_gis_islandpick_iv4.csv.tar.gz')
CAS9_ACCESSION = 'Q99ZW2'   # S. pyogenes Cas9 (UniProt / Swiss-Prot)


def _efetch(db, acc, fmt, out):
    with open(out, 'w') as fh:
        subprocess.run(['efetch', '-db', db, '-id', acc, '-format', fmt], stdout=fh, check=True)


def _read_fasta_one(path):
    name, buf = None, []
    for line in open(path):
        if line.startswith('>'):
            name = line[1:].split()[0]
        else:
            buf.append(line.strip())
    return name, ''.join(buf)


def fetch_islandpick_truth(work):
    """Download the IslandPick reference GIs and return {accession: [(start,end), ...]}."""
    tgz = os.path.join(work, 'islandpick.csv.tar.gz')
    if not os.path.exists(tgz):
        # certificate checking stays on (the previous `-k` turned it off for a
        # download whose content decides the benchmark's truth)
        subprocess.run(['curl', '-sS', '--fail', '-o', tgz, ISLANDPICK_URL], check=True)
    with tarfile.open(tgz) as tf:
        # the archive was packed on a Mac and carries an AppleDouble metadata file,
        # `._all_gis_islandpick_iv4.csv`, ahead of the real CSV; taking the first
        # `.csv` member read that binary file and failed (or, worse, could parse it)
        member = next(m for m in tf.getmembers()
                      if m.isfile() and m.name.endswith('.csv')
                      and not os.path.basename(m.name).startswith('._'))
        tf.extract(member, work, filter='data')
        csv_path = os.path.join(work, member.name)
    gis = {acc: [] for acc in ISLANDPICK_GENOMES}
    with open(csv_path) as fh:
        for r in csv.DictReader(fh):
            if r['accession'] in gis:
                gis[r['accession']].append((int(r['start']), int(r['end'])))
    return gis


def build_islandpick_cases(work):
    cases = os.path.join(work, 'cases')
    genomes = os.path.join(work, 'genomes')
    os.makedirs(genomes, exist_ok=True)
    gis = fetch_islandpick_truth(work)
    for acc, (case, desc) in ISLANDPICK_GENOMES.items():
        d = os.path.join(cases, case); os.makedirs(d, exist_ok=True)
        gfa = os.path.join(genomes, acc + '.fasta')
        if not os.path.exists(gfa):
            _efetch('nucleotide', acc, 'fasta', gfa)
        # normalise the FASTA header to the bare accession (matches the truth contig)
        _name, seq = _read_fasta_one(gfa)
        with open(os.path.join(d, 'genome.fasta'), 'w') as fh:
            fh.write(f'>{acc}\n{seq}\n')
        loci = sorted(set(gis[acc]))
        truth = {'contig': acc, 'source': 'IslandPick (IslandViewer 4 curated reference GIs)',
                 'description': desc,
                 'insertions': [{'contig': acc, 'start': s, 'end': e, 'foreign': True}
                                for s, e in loci]}
        json.dump(truth, open(os.path.join(d, 'truth.json'), 'w'), indent=2)
        print(f'{case}: {len(loci)} GIs')


def build_francisella_case(work):
    d = os.path.join(work, 'cases', 'francisella_engineered'); os.makedirs(d, exist_ok=True)
    import shutil
    shutil.copy(os.path.join(REPO_ROOT, 'example_data', 'query.fasta'),
                os.path.join(d, 'genome.fasta'))
    truth = {'source': 'engineered example_data (documented)',
             'description': 'Francisella with an AMPC E. coli insertion and a recombined Bacillus Cry island',
             'insertions': [
                 {'contig': 'NZ_JACVMB010000018.1', 'start': 16129, 'end': 17259, 'foreign': True},
                 {'contig': 'NZ_JACVMB010000019.1', 'start': 46370, 'end': 53632, 'foreign': True}]}
    json.dump(truth, open(os.path.join(d, 'truth.json'), 'w'), indent=2)
    print('francisella_engineered: 2 loci')


def build_crispr_case(work):
    """Plant the real S. pyogenes Cas9 CDS into a clean E. coli MG1655 slice."""
    sys.path.insert(0, os.path.join(REPO_ROOT, 'tests'))
    from _synth import back_translate
    genomes = os.path.join(work, 'genomes')
    mg_path = os.path.join(genomes, 'NC_000913.3.fasta')
    if not os.path.exists(mg_path):
        _efetch('nucleotide', 'NC_000913.3', 'fasta', mg_path)
    _name, mg = _read_fasta_one(mg_path)
    cas9_faa = os.path.join(work, 'cas9.faa')
    if not os.path.exists(cas9_faa):
        _efetch('protein', CAS9_ACCESSION, 'fasta', cas9_faa)
    cas9_aa = ''.join(l.strip() for l in open(cas9_faa) if not l.startswith('>'))
    cas9_cds = back_translate(cas9_aa)
    slice_start, slice_len, ins_at = 3_000_000, 200_000, 100_000   # clear of MG1655's GIs
    host = mg[slice_start:slice_start + slice_len]
    seq = host[:ins_at] + cas9_cds + host[ins_at:]
    d = os.path.join(work, 'cases', 'crispr_cas9_knockin'); os.makedirs(d, exist_ok=True)
    open(os.path.join(d, 'genome.fasta'), 'w').write('>ecoli_crispr_cas9\n' + seq + '\n')
    truth = {'contig': 'ecoli_crispr_cas9',
             'source': f'semi-synthetic: real S. pyogenes Cas9 ({CAS9_ACCESSION}) knocked into a clean E. coli MG1655 slice',
             'description': 'CRISPR/Cas9 engineering signature: Streptococcus Cas9 in an E. coli host',
             'insertions': [{'contig': 'ecoli_crispr_cas9', 'start': ins_at + 1,
                             'end': ins_at + len(cas9_cds), 'foreign': True}]}
    json.dump(truth, open(os.path.join(d, 'truth.json'), 'w'), indent=2)
    print(f'crispr_cas9_knockin: Cas9 {len(cas9_cds)} bp at {ins_at}')


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--work', default=os.path.expanduser('~/alienist_bench'))
    args = ap.parse_args(argv)
    os.makedirs(args.work, exist_ok=True)
    build_islandpick_cases(args.work)
    build_francisella_case(args.work)
    build_crispr_case(args.work)
    print(f'\nCases under {os.path.join(args.work, "cases")}. Next: align+parse each, then '
          f'`alienist calibrate --benchmark_dir {os.path.join(args.work, "cases")} --write_calibration`.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
