#!/usr/bin/env python3
"""Unified foreign-region caller.

Alienist computes several foreign-DNA signals in separate places: identified foreign
insertions (interrupting a single gene), organism-conflict subranges (a region assigned
to a different family than its host), compositional anomalies (GC / tetranucleotide
windows independent of protein hits), mobility genes (integrase / transposase / phage),
and the optional nucleotide-taxonomy layer. Historically each was reported in its own
file and never combined, so foreign DNA that does not interrupt a single gene -- an
intergenic non-coding insert, a multi-gene genomic island, a prophage, a contig-edge
element -- was under-detected or only surfaced as a coarse "conflict".

This module fuses those signals into one ranked list of foreign *regions*. It is pure
(no DIAMOND, no I/O): `parse.py` gathers the candidate features from the data it already
computes, and this module merges overlapping features into regions and scores each one.

Scoring reuses the evidence-blend philosophy of
`global_functions.insertion_confidence`: taxonomy and composition are the primary signals
(renormalised over whichever are present, so a sparse-evidence region is never imputed
toward a favourable middle), while mobility and nucleotide-taxonomy are corroborating
signals that add a bounded bonus -- on their own they cannot reach a high call. The
taxonomy signal is damped by the host contig's assignment confidence, because a
host-vs-donor family mismatch is unreliable when the host itself is only a
nearest-relative (reference-bias) guess.
"""

from alienist.types import MergedRegion, RegionFeature
from alienist import global_functions


# ---- feature merging -------------------------------------------------------

def merge_feature_regions(features: list[RegionFeature], gap: int = 0) -> list[MergedRegion]:
    """Merge overlapping/adjacent candidate features into regions, per contig.

    `features` is a list of dicts, each at least {'contig', 'start', 'end', 'etype'}
    and carrying any additional detail keys. Two features merge (regardless of
    etype) when they overlap, or when the second starts no more than `gap` bp past
    the first's end -- so with the default gap=0 only overlapping features merge
    (directly adjacent features, e.g. 1-10 and 11-20, stay separate).
    Coordinates are 1-based inclusive.
    Returns a sorted list of region dicts:
        {'contig', 'start', 'end', 'etypes': [sorted unique etypes],
         'features': [the contributing feature dicts]}
    Callers extract what they need (donor, window z, ...) from `features`.
    """
    by_contig: dict[str, list] = {}
    for f in features:
        s, e = int(f['start']), int(f['end'])
        by_contig.setdefault(f['contig'], []).append((min(s, e), max(s, e), f))

    regions = []
    for contig in sorted(by_contig):
        spans = sorted(by_contig[contig], key=lambda x: (x[0], x[1]))
        cur_s, cur_e, members = spans[0][0], spans[0][1], [spans[0][2]]
        for s, e, f in spans[1:]:
            if s <= cur_e + gap:
                cur_e = max(cur_e, e)
                members.append(f)
            else:
                regions.append(_finalise_region(contig, cur_s, cur_e, members))
                cur_s, cur_e, members = s, e, [f]
        regions.append(_finalise_region(contig, cur_s, cur_e, members))
    return regions


def _finalise_region(contig: str, start: int, end: int, members: list) -> MergedRegion:
    etypes = sorted({m['etype'] for m in members})
    return {'contig': contig, 'start': start, 'end': end,
            'etypes': etypes, 'features': list(members)}


# ---- scoring ---------------------------------------------------------------

def _host_confidence_factor(host_confidence: str) -> float:
    """Reliability multiplier for the taxonomy signal from the host assignment
    confidence. A family mismatch means little when the host is only a
    nearest-relative guess. Unknown/absent -> a middling 0.6."""
    return {'high': 1.0, 'medium': 0.7, 'low': 0.4}.get((host_confidence or '').lower(), 0.6)


def score_region(tax_distance, host_confidence, gc_z, tetra_z, mobility,
                 nucleotide_relation, tsd=False, params=None):
    """Fused foreign-evidence index in [0, 1] (NOT a probability) plus a call label,
    the number of contributing signals, and which signals contributed.

    Primary signals (renormalised over whichever are present):
      - taxonomy:    host-vs-donor taxonomic distance in [0, 1], damped by the host
                     assignment confidence. Pass None when no donor family is known.
      - composition: normalised max of |gc_z| and |tetra_z| (window robust z-scores).
                     Pass None for a signal that is unavailable. On its own (no
                     taxonomy), it is capped below the 'high' threshold, since a
                     compositional anomaly with no corroboration is a weak signal.
    Corroborating signals (bounded additive bonuses; cannot reach a high call alone):
      - mobility:            a mobility gene / element overlaps the region (truthy).
      - nucleotide_relation: 'foreign' (bonus), 'weak', 'host' or '' (none) from the sourmash layer.
      - tsd:                 a target-site duplication flanks the region (truthy), the
                             structural hallmark of transposon/IS integration.

    Returns (score, call, n_signals, evidence) where evidence is a comma-joined list of
    the contributing signal names and call is 'high'/'medium'/'low'.
    Weights/thresholds come from STAT_PARAMS (calibratable via _calibration.json).
    """
    P = params if params is not None else global_functions.STAT_PARAMS
    primary = []  # (weight, value, name)
    contributing = []

    if tax_distance is not None:
        val = max(0.0, min(tax_distance, 1.0)) * _host_confidence_factor(host_confidence)
        primary.append((P['region_weight_taxonomy'], val, 'taxonomy'))
        contributing.append('taxonomy')

    comp_sub = []
    z_sat = P['tetra_z_saturate']
    if gc_z is not None:
        comp_sub.append(min(abs(gc_z) / z_sat, 1.0))
    if tetra_z is not None:
        comp_sub.append(min(abs(tetra_z) / z_sat, 1.0))
    if comp_sub:
        primary.append((P['region_weight_composition'], sum(comp_sub) / len(comp_sub), 'composition'))
        contributing.append('composition')

    if primary:
        wsum = sum(w for w, _, _ in primary)
        score = sum(w * v for w, v, _ in primary) / wsum
        # composition with no taxonomic corroboration is a weak standalone signal:
        # cap the PRIMARY blend at the calibrated composition-only ceiling so a
        # noisy anomaly cannot over-call on its own. The cap deliberately applies
        # before the additive bonuses: a mobility / nucleotide / TSD corroboration
        # is exactly the extra evidence that justifies lifting such a region,
        # potentially past the 'medium' or 'high' thresholds.
        if tax_distance is None:
            score = min(score, P['region_composition_only_cap'])
    else:
        score = 0.0

    if mobility:
        score += P['region_mobility_bonus']
        contributing.append('mobility')
    if nucleotide_relation == 'foreign':
        score += P['region_nucleotide_bonus']
        contributing.append('nucleotide')
    if tsd:
        score += P['region_tsd_bonus']
        contributing.append('tsd')

    score = round(max(0.0, min(score, 1.0)), 4)
    if score >= P['region_high']:
        call = 'high'
    elif score >= P['region_medium']:
        call = 'medium'
    else:
        call = 'low'
    return score, call, len(contributing), ','.join(contributing)


def _parse_float(value: object) -> float | None:
    """Parse a possibly-blank TSV cell to float, or None."""
    try:
        s = str(value).strip()
        return float(s) if s not in ('', 'None') else None
    except (TypeError, ValueError):
        return None


def signals_from_row(row: dict) -> dict:
    """Extract score_region's signal arguments from a .foreign_regions.tsv row.

    The single shared reader of the region-TSV scoring columns, so `calibrate`
    (re-fitting weights) and `classify` (re-scoring after nucleotide
    back-population) reconstruct exactly the signals `parse` scored with.
    Returns a dict with keys tax_distance, host_confidence, gc_z, tetra_z,
    mobility, nucleotide_relation, tsd, plus composition_only (True when the
    region has no taxonomic/protein corroboration)."""
    etypes = {e.strip() for e in (row.get('evidence_types', '') or '').split(',') if e.strip()}
    composition_only = bool(etypes) and etypes <= {'composition', 'unassigned'}
    return {
        'tax_distance': _parse_float(row.get('taxonomic_distance')),
        'host_confidence': row.get('host_confidence', '') or '',
        'gc_z': _parse_float(row.get('gc_z')),
        'tetra_z': _parse_float(row.get('tetra_z')),
        'mobility': row.get('mobility', '') or '',
        'nucleotide_relation': row.get('nucleotide_relation', '') or '',
        'tsd': (row.get('tsd', '') or '').strip().lower() == 'yes',
        'composition_only': composition_only,
    }
