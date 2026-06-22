#!/usr/bin/env python3
"""Build a ProPol TSV metadata file from a UniRef FASTA.

UniRef (UniRef100/90/50) is pre-clustered UniProt and is a convenient ready-made
"reduced" database for the fast pass of `propol screen`. Unlike UniProtKB it does
not ship a `.dat` file, so the SwissProt metadata builder cannot ingest it. This
helper reads a UniRef FASTA and writes the generic TSV metadata that `parse`
accepts (`--metadata_format tsv`):

    id	taxonomy_id	organism	organism_classification	sequence_length

A UniRef FASTA header looks like:

    >UniRef90_P99999 Cytochrome c n=1322 Tax=Eukaryota TaxID=2759 RepID=CYC_HUMAN

so id, organism (Tax=), taxonomy_id (TaxID=) and the representative sequence
length come straight from the file. The full lineage (organism_classification)
is NOT in UniRef, so it is resolved from an NCBI taxonomy dump (nodes.dmp +
names.dmp from taxdump.tar.gz) when one is supplied with --taxdump.

Caveat: UniRef taxonomy is the *common (LCA) taxon* of the cluster, which may be
coarser than a species. ProPol derives the genus/family labels from the tail of
the lineage, so for UniRef those labels reflect the cluster's common-taxon rank.
UniRef90 keeps this specific; UniRef50 can be much coarser.
"""

import argparse
import os
import sys
import logging
import gzip
import re

from Bio import SeqIO

software_description = '''
                        Convert a UniRef FASTA into ProPol TSV metadata, resolving
                        lineage from an NCBI taxonomy dump (nodes.dmp + names.dmp).
                        '''

log = logging.getLogger('propol.uniref_metadata')

# UniRef header: "<id> <cluster name> n=<int> Tax=<organism> TaxID=<id> RepID=<id>"
# Fields are matched independently so the parser is robust to header variations.
_TAX_RE = re.compile(r'Tax=(.*?)\s+TaxID=(\S*)')

# high-level NCBI nodes that UniProt lineages omit
_TRIM_NAMES = {'root', 'cellular organisms'}


def _open_maybe_gzip(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt')
    return open(path, 'r')


def parse_uniref_header(description):
    """Parse a UniRef FASTA header (without the leading '>') into a dict, or None.

    Returns None if the header lacks the UniRef Tax=/TaxID= fields (not a UniRef
    FASTA). The id is the first whitespace-delimited token."""
    description = description.strip()
    if not description:
        return None
    m = _TAX_RE.search(description)
    if not m:
        return None
    taxid = m.group(2)
    return {
        'id': description.split(None, 1)[0],
        'organism': m.group(1).strip(),
        'taxid': int(taxid) if taxid.isdigit() else 0,
    }


def load_taxonomy(taxdump_dir):
    """Load NCBI nodes.dmp + names.dmp into (parent: {taxid:parent}, names: {taxid:scientific_name})."""
    nodes_path = os.path.join(taxdump_dir, 'nodes.dmp')
    names_path = os.path.join(taxdump_dir, 'names.dmp')
    if not (os.path.exists(nodes_path) and os.path.exists(names_path)):
        raise FileNotFoundError(f'Expected nodes.dmp and names.dmp in {taxdump_dir}')

    parent = {}
    with open(nodes_path) as fo:
        for line in fo:
            fields = [f.strip() for f in line.split('|')]
            taxid = int(fields[0])
            parent[taxid] = int(fields[1])

    names = {}
    with open(names_path) as fo:
        for line in fo:
            fields = [f.strip() for f in line.split('|')]
            # fields: tax_id, name_txt, unique_name, name_class
            if len(fields) >= 4 and fields[3] == 'scientific name':
                names[int(fields[0])] = fields[1]
    return parent, names


def lineage_for(taxid, parent, names):
    """Return the scientific-name lineage root->leaf (including the leaf taxon)."""
    chain = []
    seen = set()
    current = taxid
    while current and current not in seen:
        seen.add(current)
        name = names.get(current)
        if name and name not in _TRIM_NAMES:
            chain.append(name)
        nxt = parent.get(current)
        if nxt is None or nxt == current:  # reached root (root's parent is itself)
            break
        current = nxt
    chain.reverse()  # root -> leaf
    return chain


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')

    argparser = argparse.ArgumentParser(description=software_description)
    argparser.add_argument('-i', '--input', required=True, help='Path to a UniRef FASTA file (e.g. uniref90.fasta.gz)')
    argparser.add_argument('-o', '--output', required=True, help='Path to the output TSV metadata file')
    argparser.add_argument('--taxdump', required=False, default=None, help='Path to a directory containing NCBI nodes.dmp and names.dmp (from taxdump.tar.gz). Without it, lineage is set to just the organism name and family/genus-based foreign detection is degraded')
    args = argparser.parse_args(argv)

    if not os.path.exists(args.input):
        log.error(f'Could not locate input FASTA at path: {args.input}')
        return 1

    ## load taxonomy if provided
    parent = names = None
    if args.taxdump is not None:
        if not os.path.isdir(args.taxdump):
            log.error(f'--taxdump must be a directory containing nodes.dmp and names.dmp: {args.taxdump}')
            return 1
        log.info('Loading NCBI taxonomy (nodes.dmp + names.dmp)...')
        try:
            parent, names = load_taxonomy(args.taxdump)
        except FileNotFoundError as e:
            log.error(str(e))
            return 1
        log.info(f'Loaded {len(parent)} taxonomy nodes')
    else:
        log.warning('No --taxdump provided: organism_classification will contain only the organism name; '
                    'family/genus-based foreign detection will be degraded')
    ##/

    ## stream the FASTA and write TSV rows
    num_written = 0
    num_skipped = 0
    num_missing_lineage = 0
    with open(args.output, 'w') as out:
        out.write('\t'.join(['id', 'taxonomy_id', 'organism', 'organism_classification', 'sequence_length']) + '\n')
        with _open_maybe_gzip(args.input) as fin:
            for record in SeqIO.parse(fin, 'fasta'):
                meta = parse_uniref_header(record.description)
                if meta is None:
                    num_skipped += 1
                    continue

                if parent is not None and meta['taxid']:
                    lineage = lineage_for(meta['taxid'], parent, names)
                    if not lineage:
                        lineage = [meta['organism']]
                        num_missing_lineage += 1
                else:
                    lineage = [meta['organism']] if meta['organism'] else []
                    if parent is not None:
                        num_missing_lineage += 1

                out.write('\t'.join([
                    meta['id'],
                    str(meta['taxid']),
                    meta['organism'],
                    ';'.join(lineage),
                    str(len(record.seq)),
                ]) + '\n')
                num_written += 1
    ##/

    log.info(f'Wrote {num_written} metadata rows to {args.output}')
    if num_skipped:
        log.warning(f'Skipped {num_skipped} records whose headers did not match the UniRef format')
    if num_missing_lineage:
        log.warning(f'{num_missing_lineage} records had no resolvable lineage (used the organism name only)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
