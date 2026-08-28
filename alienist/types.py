"""Shapes of the dictionaries the pipeline passes between its stages.

The data model is dict-of-dict throughout. That is workable, but it has one
failure mode worth guarding: a misspelled key does not raise, it produces a
blank TSV column, and a blank column in an output nobody reads closely can
survive a release. `TypedDict` makes those keys checkable without changing a
single runtime behaviour -- these are annotations, not validators, and nothing
here is constructed or enforced at run time.

Coverage is deliberately partial. The three shapes below are the ones that cross
module boundaries and get written to output; local scratch dicts are left alone.
`total=False` is used where a producer genuinely omits keys, which is common
here: several detail keys exist only for one `etype`.

The mypy job that reads these is advisory and does not gate CI (see
`.github/workflows/ci.yml`). It is a way to find the misspelling before a user
does, not a wall to argue with.
"""

from typing import Any, Literal, TypedDict

__all__ = ['DiamondHit', 'RegionFeature', 'MergedRegion', 'HostInfo']


class DiamondHit(TypedDict):
    """One parsed DIAMOND alignment row, as built by `parse.parse_diamond_hits`.

    Keyed in `diamond_idx_hits` by `idx`. Coordinates are 1-based inclusive;
    `qcoords`/`rcoords` are two-element [start, end] lists, not tuples, because
    downstream code assigns into them.
    """

    qname: str
    qcoords: list[int]
    sID: str
    rname: str
    rcoords: list[int]
    perc_ident: float
    num_MM: int
    num_GO: int
    ident_MM: float
    ident_protein: float
    alen: int
    r_aln_frac: float
    strand: str
    numBP_aligned_noGaps: int
    numBP_gaps: int
    r_numBP_gaps: int
    q_numBP_gaps: int
    eval: float
    bitscore: float
    idx: str
    taxid: int
    organism: str
    rseq: str
    qseq: str


#: the evidence kinds the region caller fuses; `parse` produces all five
EvidenceType = Literal['insertion', 'conflict', 'composition', 'unassigned',
                       'mobility', 'foreign_contig']


class RegionFeature(TypedDict, total=False):
    """One candidate foreign feature fed to `regions.merge_feature_regions`.

    Only contig/start/end/etype are always present. The remaining keys are
    etype-specific detail that the region caller reads opportunistically with
    `.get()`, which is exactly why a typo here is silent: a missing key yields a
    blank column rather than an error.
    """

    contig: str
    start: int
    end: int
    etype: EvidenceType
    #: conflict / insertion / foreign_contig
    tax_distance: float | None
    #: conflict / insertion / mobility / foreign_contig. Note the name: it is
    #: `donor_org`, not `donor_organism`, at every producer.
    donor_org: str
    #: conflict / insertion / foreign_contig
    donor_family: str
    #: composition and unassigned only
    gc_z: float | None
    #: composition, unassigned and insertion
    tetra_z: float | None
    #: insertion and mobility
    mobility: str
    #: insertion only
    tsd: bool
    #: insertion only
    ins_name: str
    #: foreign_contig only -- the genome-level family, since the contig's own
    #: dominant family is the donor in that case
    host_family: str


class MergedRegion(TypedDict):
    """A region returned by `regions.merge_feature_regions`."""

    contig: str
    start: int
    end: int
    etypes: list[str]
    features: list[RegionFeature]


class HostInfo(TypedDict, total=False):
    """Per-contig host assignment, as `call_foreign_regions` consumes it."""

    family: str
    genus: str
    confidence: str
    resolved_rank: str


#: `parse` stores per-contig assignment state under many keys and mutates it in
#: place across iterations; it is not stable enough to pin usefully yet, so it
#: is named rather than described.
AssignmentData = dict[str, Any]
