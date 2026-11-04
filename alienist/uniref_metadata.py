#!/usr/bin/env python3
"""Build a Alienist TSV metadata file from a UniRef FASTA.

UniRef (UniRef100/90/50) is pre-clustered UniProt and is a convenient ready-made
"reduced" database for the fast pass of `alienist screen`. Unlike UniProtKB it does
not ship a `.dat` file, so the SwissProt metadata builder cannot ingest it. This
helper reads a UniRef FASTA and writes the generic TSV metadata that `parse`
accepts (`--metadata_format tsv`):

    id	taxonomy_id	organism	organism_classification	sequence_length	protein_name	family	genus

A UniRef FASTA header looks like:

    >UniRef90_P99999 Cytochrome c n=1322 Tax=Eukaryota TaxID=2759 RepID=CYC_HUMAN

so id, organism (Tax=), taxonomy_id (TaxID=) and the representative sequence
length come straight from the file. The full lineage (organism_classification)
is NOT in UniRef, so it is resolved from an NCBI taxonomy dump (nodes.dmp +
names.dmp from taxdump.tar.gz) when one is supplied with --taxdump.

The lineage follows the UniProt OC-line convention (it ends at the genus: the
species node and everything below it are dropped), because `parse` without a
taxdump reads family and genus positionally from its last two entries. A
leaf-inclusive lineage put the species in the "genus" slot and the genus in the
"family" slot, so two clusters of one species (E. coli vs E. coli K-12) looked
like a cross-family conflict. The `family` and `genus` columns carry the names
resolved by true rank from the taxdump (empty when the cluster's common taxon sits
above that rank); `parse` prefers them over the positional guess.

Caveat: UniRef taxonomy is the *common (LCA) taxon* of the cluster, which may be
coarser than a species, so a cluster can have no genus or even no family.
UniRef90 keeps this specific; UniRef50 can be much coarser. An unresolved family
is reported as such and compared through the lineages: it differs from the host
when the lineages diverge, not when one is an ancestor of the other.
"""

import argparse
import os
import sys
import logging
import re

from Bio import SeqIO

from alienist import taxonomy as taxonomy_module

from alienist import global_functions

software_description = '''
                        Convert a UniRef FASTA into Alienist TSV metadata, resolving
                        lineage from an NCBI taxonomy dump (nodes.dmp + names.dmp).
                        '''

log = logging.getLogger('alienist.uniref_metadata')

# UniRef header: "<id> <cluster name> n=<int> Tax=<organism> TaxID=<id> RepID=<id>"
# Fields are matched independently so the parser is robust to header variations.
_TAX_RE = re.compile(r'Tax=(.*?)\s+TaxID=(\S*)')

# high-level NCBI nodes that UniProt lineages omit
_TRIM_NAMES = {'root', 'cellular organisms'}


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
    # the cluster name sits between the id and " n=" -> the protein name/description
    # (carries integrase/transposase/... for mobility-element corroboration)
    rest = description.split(None, 1)
    cluster_name = ''
    if len(rest) > 1:
        cluster_name = re.split(r'\s+n=', rest[1], maxsplit=1)[0].strip()
    return {
        'id': rest[0],
        'organism': m.group(1).strip(),
        'taxid': int(taxid) if taxid.isdigit() else 0,
        'description': cluster_name,
    }


def load_taxonomy(taxdump_dir):
    """Load NCBI nodes.dmp + names.dmp into (parent: {taxid:parent}, names: {taxid:scientific_name}).

    Thin wrapper over alienist.taxonomy.Taxonomy.load (shared with parse) kept for
    backward compatibility; returns just the parent/names maps. main() uses the
    full Taxonomy (with ranks) so it can cut the lineage at the species and
    resolve family/genus by rank."""
    tax = taxonomy_module.Taxonomy.load(taxdump_dir)
    return tax.parent, tax.names


def lineage_for(taxid, parent, names, rank=None):
    """Scientific-name lineage root->genus in the UniProt OC-line convention.

    With a `rank` map the species node and everything below it are dropped (see
    the module docstring); without one (the legacy two-map call) no rank is
    known and the leaf is kept."""
    tax = taxonomy_module.Taxonomy(parent, rank or {}, names)
    return tax.lineage_names(taxid, trim=_TRIM_NAMES, drop_species=rank is not None)


def rank_labels(taxid, tax):
    """(family, genus) names of a taxid resolved by true rank, '' where the
    taxon (a UniRef cluster's common ancestor) sits above that rank."""
    return (tax.name_at_rank(taxid, 'family') or '',
            tax.name_at_rank(taxid, 'genus') or '')


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')

    argparser = argparse.ArgumentParser(description=software_description)
    argparser.add_argument('-i', '--input', required=True, help='Path to a UniRef FASTA file (e.g. uniref90.fasta.gz)')
    argparser.add_argument('-o', '--output', required=True, help='Path to the output TSV metadata file')
    argparser.add_argument('--taxdump', required=False, default=None, help='Path to a directory containing NCBI nodes.dmp and names.dmp (from taxdump.tar.gz). Without it, lineages, families and genera are left unresolved and parse cannot call a donor foreign by family')
    args = argparser.parse_args(argv)

    if not os.path.exists(args.input):
        log.error(f'Could not locate input FASTA at path: {args.input}')
        return 1

    ## load taxonomy if provided
    tax = None
    if args.taxdump is not None:
        if not os.path.isdir(args.taxdump):
            log.error(f'--taxdump must be a directory containing nodes.dmp and names.dmp: {args.taxdump}')
            return 1
        log.info('Loading NCBI taxonomy (nodes.dmp + names.dmp)...')
        try:
            tax = taxonomy_module.Taxonomy.load(args.taxdump)
        except FileNotFoundError as e:
            log.error(str(e))
            return 1
        log.info(f'Loaded {len(tax.parent)} taxonomy nodes')
    else:
        log.warning('No --taxdump provided: lineages, families and genera are left unresolved, so '
                    'parse cannot call a donor foreign by family (only composition, mobility and '
                    'the nucleotide layer remain). Supply --taxdump for family-level foreign calls')

    ## stream the FASTA and write TSV rows
    num_written = 0
    num_skipped = 0
    num_missing_lineage = 0
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    # write via a temp file + atomic rename, so an interrupted run cannot leave a
    # truncated TSV that parse would read without complaint
    tmp_output = args.output + '.tmp'
    with open(tmp_output, 'w') as out:
        columns = ['id', 'taxonomy_id', 'organism', 'organism_classification',
                   'sequence_length', 'protein_name']
        # rank-resolved labels; '' means unresolved at that rank. Written with or
        # without a taxdump, so parse never falls back to a positional guess on
        # a lineage that is not one
        columns += ['family', 'genus']
        out.write('\t'.join(columns) + '\n')
        with global_functions.open_maybe_gzip(args.input) as fin:
            for record in SeqIO.parse(fin, 'fasta'):
                meta = parse_uniref_header(record.description)
                if meta is None:
                    num_skipped += 1
                    continue

                # An unknown lineage is written EMPTY, never as [organism]: parse
                # reads family and genus positionally from the lineage's last two
                # entries, so a one-element "lineage" made each organism name its
                # own family -- E. coli and E. coli K-12 two families, the host's
                # own strain a confident foreign donor (audit 2026-11-01 H6).
                family = genus = ''
                lineage = []
                if tax is not None and meta['taxid']:
                    lineage = tax.lineage_names(meta['taxid'], trim=_TRIM_NAMES, drop_species=True)
                    if lineage:
                        family, genus = rank_labels(meta['taxid'], tax)
                    else:
                        num_missing_lineage += 1
                elif tax is not None:
                    num_missing_lineage += 1

                fields = [
                    meta['id'],
                    str(meta['taxid']),
                    meta['organism'],
                    ';'.join(lineage),
                    str(len(record.seq)),
                    meta.get('description', ''),
                ]
                fields += [family, genus]
                out.write('\t'.join(fields) + '\n')
                num_written += 1
    # an output named .gz is written gzip: parse decides by the name
    if args.output.endswith('.gz'):
        global_functions.gzip_in_place(tmp_output)
    os.replace(tmp_output, args.output)

    log.info(f'Wrote {num_written} metadata rows to {args.output}')
    if num_skipped:
        log.warning(f'Skipped {num_skipped} records whose headers did not match the UniRef format')
    if num_missing_lineage:
        log.warning(f'{num_missing_lineage} records had no resolvable lineage (left unresolved)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
