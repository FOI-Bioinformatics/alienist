"""Argument definitions shared between `parse` and `screen`.

`screen` runs `parse` internally and forwards a subset of its options. That
subset used to be hand-redeclared in `screen`, with hand-rewritten help text and
a hand-maintained tuple of names to forward, so every new `parse` option had to
be copied across by hand -- and six never were:
`--composition_background`, `--composition_local_span`,
`--composition_informative`, `--composition_score`, `--composition_zthreshold`
and `--no_foreign_regions`. Users of the workflow the documentation calls
thorough could not reach any of them, including the `local` background that
`parse`'s own help describes as better on large or variable genomes.

Defining them once here and deriving the forwarding list from the definitions
means a new option is reachable from both entry points by construction.

The two parsers differ in one respect, which is why `defaults` is a parameter:
`parse` needs its real defaults, while in `screen` an option must be
distinguishable as "not given" so only explicit choices are forwarded. `screen`
therefore declares them with `None`/`False` and forwards what the user set.
"""


import argparse

from alienist import taxonomy as taxonomy_module


# ---- numeric argparse types ---------------------------------------------------
# argparse's bare `type=int` accepts any integer, so `--composition_step 0` used
# to crash deep inside the composition scan and `--threads 0` silently ran
# sequentially. These validators reject out-of-range values at the command line
# with a message that names the option.

def _bounded(parse, lo=None, hi=None, lo_open=False, hi_open=False, kind='number'):
    def convert(text):
        try:
            value = parse(text)
        except (TypeError, ValueError):
            raise argparse.ArgumentTypeError(f'expected {kind}, got {text!r}') from None
        if value != value:  # NaN
            raise argparse.ArgumentTypeError(f'expected {kind}, got {text!r}')
        if lo is not None and (value < lo or (lo_open and value == lo)):
            raise argparse.ArgumentTypeError(f'must be {">" if lo_open else ">="} {lo}, got {text!r}')
        if hi is not None and (value > hi or (hi_open and value == hi)):
            raise argparse.ArgumentTypeError(f'must be {"<" if hi_open else "<="} {hi}, got {text!r}')
        return value
    convert.__name__ = kind.replace(' ', '_')
    return convert


positive_int = _bounded(int, lo=1, kind='positive integer')
non_negative_int = _bounded(int, lo=0, kind='non-negative integer')
positive_float = _bounded(float, lo=0, lo_open=True, kind='positive number')
non_negative_float = _bounded(float, lo=0, kind='non-negative number')
percent = _bounded(float, lo=0, hi=100, kind='percent (0-100)')
unit_interval = _bounded(float, lo=0, hi=1, lo_open=True, kind='fraction in (0, 1]')


# (name, kwargs for parse) for options taking a value. `screen` declares the same
# option with default=None; anything else is copied verbatim.
_VALUE_OPTIONS = (
    ('taxdump', dict(
        default=None,
        help='Path to an NCBI taxdump directory (containing nodes.dmp and names.dmp). '
             'When provided, family/genus are resolved by their true taxonomic rank and a '
             'foreign insertion is graded by how far the donor and host diverge. Without '
             'it, family/genus fall back to the positional last-two lineage entries '
             '(default: off)')),
    ('foreign_rank_threshold', dict(
        default='family', choices=tuple(taxonomy_module.STANDARD_RANKS),
        help='With --taxdump, the divergence rank at or above which an insertion is '
             'called foreign. e.g. "family" calls anything that does not share a family '
             'with its host foreign (default: "family")')),
    ('expected_ident', dict(
        default=90, type=percent,
        help='Minimum identity threshold for organism assignment (default: 90)')),
    ('min_donor_identity', dict(
        default=None, type=percent,
        help='Minimum identity for SECONDARY (non-host) organism candidates during the '
             'iterative per-contig assignment. Lower than --expected_ident, this lets a '
             'divergent foreign organism still win its own range and be reported as a '
             'foreign region. Values well below --expected_ident also admit distant '
             'homologues of host proteins, which adds spurious regions and can displace '
             'the host; see docs/usage.md. Default: same as --expected_ident')),
    ('lca_margin', dict(
        default=2.0, type=non_negative_float,
        help='Identity margin (percent) within which competing organisms are treated as '
             'tied for the per-contig LCA reported in the query output (default: 2.0)')),
    ('min_ins_del_size', dict(
        default=100, type=non_negative_int,
        help='Minimum size in base pairs to classify an insertion/deletion as "large" '
             '(default: 100)')),
    ('region_merge_gap', dict(
        default=0, type=non_negative_int,
        help='Merge candidate foreign features within this many bp into one region for '
             '<basename>.foreign_regions.tsv (default: 0)')),
    ('composition_window', dict(
        default=5000, type=positive_int,
        help='Window size in bp for the compositional anomaly scan (default: 5000)')),
    ('composition_step', dict(
        default=2500, type=positive_int,
        help='Step size in bp between windows for the compositional anomaly scan '
             '(default: 2500)')),
    ('composition_fdr', dict(
        default=0.05, type=unit_interval,
        help='Benjamini-Hochberg false-discovery-rate q-value cutoff for flagging a '
             'window anomalous. This is the primary significance gate (default: 0.05)')),
    ('composition_background', dict(
        default='contig', choices=('contig', 'local'),
        help='Background for the compositional z-scores: the whole contig, or a local '
             'flank around each window (SigHunt-style), which is better on large or '
             'variable genomes (default: "contig")')),
    ('composition_local_span', dict(
        default=50000, type=positive_int,
        help='Flank size in bp on each side for --composition_background local '
             '(default: 50000)')),
    ('composition_score', dict(
        default='robust_z', choices=('robust_z', 'dias'),
        help='Per-window compositional score: a robust z, or the DIAS discriminant '
             '(default: "robust_z")')),
    ('composition_zthreshold', dict(
        default=None, type=non_negative_float,
        help='Optional ADDITIONAL |z| requirement (GC or tetranucleotide): when set, an '
             'FDR-passing window must also reach this score to be flagged anomalous. It '
             'never bypasses the FDR gate (default: off)')),
)

# store_true flags: forwarded by presence rather than by value.
_FLAG_OPTIONS = (
    ('composition_informative', dict(
        help='Weight tetranucleotides by how informative they are across the genome '
             '(SigHunt-style) rather than treating all k-mers equally (default: off)')),
    ('no_foreign_regions', dict(
        help='Do not write <basename>.foreign_regions.tsv (default: write it)')),
)

#: dests forwarded from screen to parse as `--name value`
PASSTHROUGH_VALUE_OPTIONS = tuple(name for name, _kw in _VALUE_OPTIONS)
#: dests forwarded from screen to parse as a bare `--name`
PASSTHROUGH_FLAG_OPTIONS = tuple(name for name, _kw in _FLAG_OPTIONS)
#: every dest screen forwards, in declaration order
PASSTHROUGH_PARSE_OPTIONS = PASSTHROUGH_VALUE_OPTIONS + PASSTHROUGH_FLAG_OPTIONS

#: the subset also forwarded to screen's FIRST parse (the fast pass). That parse
#: exists only to emit the unidentified-insertion regions the sensitive pass
#: re-aligns, and these are the options that decide which regions it emits:
#: the identity thresholds govern which organism wins a range, and the size
#: threshold which insertions count as large. Everything else (composition
#: scan, region caller, taxonomy grading, LCA reporting) shapes the FINAL
#: outputs only and is left to the final parse. Before 1.8 the first parse got
#: none of these, so a user raising --expected_ident saw its regions chosen at
#: parse's default.
PASS1_PARSE_OPTIONS = ('expected_ident', 'min_donor_identity', 'min_ins_del_size')
assert set(PASS1_PARSE_OPTIONS) <= set(PASSTHROUGH_VALUE_OPTIONS)


def add_parse_passthrough_arguments(parser, defaults=True):
    """Declare the shared parse options on `parser`.

    defaults=True gives parse's real defaults. defaults=False (screen) declares
    every option as unset -- None for values, False for flags -- so that
    forwarded_parse_args can tell "the user chose this" from "left alone", and
    parse's own defaults continue to apply to anything not given.
    """
    for name, kwargs in _VALUE_OPTIONS:
        kwargs = dict(kwargs)
        if not defaults:
            kwargs['default'] = None
            kwargs['help'] = 'Passed to parse: ' + kwargs['help']
        parser.add_argument('--' + name, required=False, **kwargs)
    for name, kwargs in _FLAG_OPTIONS:
        kwargs = dict(kwargs)
        if not defaults:
            kwargs['help'] = 'Passed to parse: ' + kwargs['help']
        parser.add_argument('--' + name, required=False, default=False,
                            action='store_true', **kwargs)
    return parser


def forwarded_parse_args(args, stage='final'):
    """The `parse` command-line fragment for whatever the user set on `screen`.

    stage='final' forwards every shared option; stage='pass1' only those in
    PASS1_PARSE_OPTIONS (see its note)."""
    if stage == 'final':
        values, flags = PASSTHROUGH_VALUE_OPTIONS, PASSTHROUGH_FLAG_OPTIONS
    elif stage == 'pass1':
        values, flags = PASS1_PARSE_OPTIONS, ()
    else:
        raise ValueError(f'unknown forwarding stage {stage!r}')
    cmd = []
    for name in values:
        value = getattr(args, name, None)
        if value is not None:
            cmd += ['--' + name, str(value)]
    for name in flags:
        if getattr(args, name, False):
            cmd.append('--' + name)
    return cmd
