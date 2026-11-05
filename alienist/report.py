#!/usr/bin/env python3
"""Generate a self-contained HTML report from a Alienist parse run.

Reads the per-run output files written by `parse` (`.query.tsv`, `.ins.tsv`,
`.query_conflicts.tsv`, `.run_info.json`, `.summary.txt`) and renders an
interactive HTML report with:
  - a provenance/summary header,
  - organism composition by assigned base pairs,
  - a foreign-insertion confidence view (taxonomic distance vs confidence),
  - an insertion location map per contig,
  - tables of foreign insertions and organism conflicts.

Plotly is an optional dependency (install with `pip install alienist[report]`).
"""

import argparse
import os
import sys
import json
import html
import logging

from alienist import global_functions

software_description = '''
                        Render an interactive HTML report from a Alienist parse output directory.
                        '''

log = logging.getLogger('alienist.report')

# Design tokens (indigo / professional)
_ACCENT = '#4f46e5'
_ACCENT_DARK = '#4338ca'
_INK = '#0f172a'
_MUTED = '#64748b'
_GRID = '#eef2f7'
_CALL_COLORS = {'high': '#dc2626', 'medium': '#d97706', 'low': '#64748b'}
_CALL_RANK = {'high': 3, 'medium': 2, 'low': 1}

# Deterministic qualitative palette (replaces non-reproducible hash()-based colors)
_PALETTE = ['#4f46e5', '#0ea5e9', '#10b981', '#f59e0b', '#ef4444', '#8b5cf6',
            '#ec4899', '#14b8a6', '#f97316', '#64748b']

_FONT = '-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif'
_MONO = 'ui-monospace,"SFMono-Regular","SF Mono","JetBrains Mono",Menlo,Consolas,monospace'


# ---- pure data loading / shaping (no plotting) ----------------------------

read_tsv = global_functions.read_tsv


def read_json(path):
    if not os.path.exists(path):
        return {}
    with open(path) as fo:
        return json.load(fo)


def organism_composition(query_rows):
    """organism name -> {'bp': total numBP_uniq, 'family': family, 'contigs': set}."""
    comp = {}
    for r in query_rows:
        name = r.get('name', '')
        try:
            bp = int(r.get('numBP_uniq', 0))
        except ValueError:
            bp = 0
        entry = comp.setdefault(name, {'bp': 0, 'family': r.get('family', ''), 'contigs': set()})
        entry['bp'] += bp
        entry['contigs'].add(r.get('query', ''))
    return comp


def insertion_start(coord_str):
    """Parse the start coordinate from an 'start-end' insertion locus string."""
    coords = global_functions.parse_coords(coord_str)
    return coords[0] if coords else 0


def _palette(keys):
    """Deterministic key -> colour mapping from a fixed qualitative palette.
    Colours are assigned in order of first appearance, so a caller passing keys
    in prominence order (e.g. most assigned bp first) gives the most prominent
    category the lead accent colour. Stable for a given input order."""
    mapping = {}
    for key in keys:
        if key not in mapping:
            mapping[key] = _PALETTE[len(mapping) % len(_PALETTE)]
    return mapping


def _fmt_bp(value):
    """Format a base-pair count with thousands separators."""
    try:
        return f'{int(value):,}'
    except (ValueError, TypeError):
        return str(value)


def _fmt_pct(value):
    """Format a 0-1 score as a whole-number percentage."""
    try:
        return f'{float(value) * 100:.0f}%'
    except (ValueError, TypeError):
        return str(value)


def dominant_organism(query_rows):
    """Return (name, bp, n_contigs) for the organism with the most assigned bp, or None."""
    comp = organism_composition(query_rows)
    if not comp:
        return None
    name, data = max(comp.items(), key=lambda kv: kv[1]['bp'])
    return name, data['bp'], len(data['contigs'])


def dominant_confidence(query_rows, name):
    """(resolved_rank, confidence) of the largest assignment for organism `name`.

    Returns ('', '') when the columns are absent (older parse outputs)."""
    rows = [r for r in query_rows if r.get('name') == name and r.get('assignment_confidence')]
    if not rows:
        return '', ''
    def _bp(r):
        try:
            return int(r.get('numBP_uniq', 0))
        except (TypeError, ValueError):
            return 0
    top = max(rows, key=_bp)
    return top.get('resolved_rank', ''), top.get('assignment_confidence', '')


# ---- figure builders (require plotly) -------------------------------------

def _apply_theme(fig, height):
    """Apply the shared visual theme to a plotly figure (title is rendered in HTML)."""
    fig.update_layout(
        font=dict(family=_FONT, size=12, color=_INK),
        paper_bgcolor='white', plot_bgcolor='white',
        height=height, margin=dict(l=12, r=18, t=18, b=42),
        legend=dict(orientation='h', yanchor='bottom', y=1.02, xanchor='right', x=1,
                    font=dict(size=11)),
        hoverlabel=dict(bgcolor=_INK, bordercolor=_INK,
                        font=dict(family=_FONT, size=12, color='white')))
    fig.update_xaxes(gridcolor=_GRID, zeroline=False, linecolor=_GRID, ticks='outside',
                     tickcolor=_GRID, tickfont=dict(color=_MUTED))
    fig.update_yaxes(gridcolor=_GRID, zeroline=False, linecolor=_GRID, ticks='outside',
                     tickcolor=_GRID, tickfont=dict(color=_MUTED))
    return fig

def _composition_figure(go, query_rows):
    comp = organism_composition(query_rows)
    items = sorted(comp.items(), key=lambda kv: kv[1]['bp'], reverse=True)[:20]
    names = [name for name, _ in items]
    bps = [d['bp'] for _, d in items]
    families = [d['family'] for _, d in items]
    fam_colors = _palette(families)
    fig = go.Figure(go.Bar(
        # organism and family names come from the metadata and are rendered as
        # HTML by Plotly (category labels and hover), so they are escaped
        x=bps, y=[_esc(n) for n in names], orientation='h',
        marker=dict(color=[fam_colors[f] for f in families],
                    line=dict(width=0)),
        customdata=[[_esc(fam), _fmt_bp(bp)] for fam, bp in zip(families, bps)],
        hovertemplate='<b>%{y}</b><br>family: %{customdata[0]}<br>%{customdata[1]} bp<extra></extra>'))
    _apply_theme(fig, max(220, 34 * len(names) + 80))
    fig.update_layout(yaxis=dict(autorange='reversed'), bargap=0.35, showlegend=False)
    fig.update_xaxes(title_text='assigned base pairs')
    return fig


def _confidence_figure(go, ins_rows):
    fig = go.Figure()
    # threshold guide lines / bands for the call levels, from the calibrated
    # parameters (the badges and the methods panel read the same values; the
    # bands used to hard-code 0.66/0.40 and would have drifted after a calibration)
    high = global_functions.STAT_PARAMS['confidence_high']
    medium = global_functions.STAT_PARAMS['confidence_medium']
    fig.add_hrect(y0=high, y1=1.02, fillcolor=_CALL_COLORS['high'], opacity=0.05, line_width=0, layer='below')
    fig.add_hrect(y0=medium, y1=high, fillcolor=_CALL_COLORS['medium'], opacity=0.05, line_width=0, layer='below')
    for thr, label, color in ((high, 'high', _CALL_COLORS['high']), (medium, 'medium', _CALL_COLORS['medium'])):
        fig.add_hline(y=thr, line=dict(color=color, width=1, dash='dot'),
                      annotation_text=f'{label} ≥ {thr:.2f}', annotation_position='top left',
                      annotation_font=dict(size=10, color=color))
    for call in ('high', 'medium', 'low'):
        # a blank distance is "no evidence" (a lineage that is an ancestor of the
        # other, or unknown); plotted at 0 it read as an identical lineage
        rows = [r for r in ins_rows if r.get('call') == call
                and str(r.get('taxonomic_distance', '')).strip() not in ('', 'None')]
        if not rows:
            continue
        fig.add_trace(go.Scatter(
            x=[float(r['taxonomic_distance']) for r in rows],
            y=[float(r.get('confidence') or 0) for r in rows],
            mode='markers', name=call,
            marker=dict(size=13, color=_CALL_COLORS[call], line=dict(width=1.5, color='white'), opacity=0.92),
            # hover text is rendered as HTML by Plotly, so names taken from FASTA
            # headers and metadata are escaped like the rest of the page
            text=[_esc(f"{r.get('ins_name')} in {r.get('ins_site')} ({r.get('ins_loci_name')})") for r in rows],
            customdata=[[r.get('gc_deviation', ''), r.get('foreign_insertion', '')] for r in rows],
            hovertemplate='<b>%{text}</b><br>tax dist: %{x}<br>confidence: %{y}<br>GC dev: %{customdata[0]}<br>foreign: %{customdata[1]}<extra></extra>'))
    _apply_theme(fig, 410)
    fig.update_xaxes(title_text='taxonomic distance (host vs insertion)', range=[-0.02, 1.02])
    fig.update_yaxes(title_text='confidence', range=[-0.02, 1.02])
    return fig


def _location_figure(go, ins_rows):
    fig = go.Figure()
    for call in ('high', 'medium', 'low'):
        rows = [r for r in ins_rows if r.get('call') == call]
        if not rows:
            continue
        fig.add_trace(go.Scatter(
            x=[insertion_start(r.get('ins_loci_coordinates', '')) for r in rows],
            y=[_esc(r.get('ins_loci_name', '')) for r in rows],
            mode='markers', name=call,
            marker=dict(size=14, symbol='diamond', color=_CALL_COLORS[call], line=dict(width=1.5, color='white')),
            text=[_esc(r.get('ins_name', '')) for r in rows],
            hovertemplate='<b>%{text}</b><br>contig: %{y}<br>position: %{x}<extra></extra>'))
    _apply_theme(fig, max(220, 32 * len({r.get('ins_loci_name') for r in ins_rows}) + 80))
    fig.update_xaxes(title_text='contig position (bp)')
    fig.update_yaxes(title_text='contig')
    return fig


def _composition_track_figure(go, comp_rows):
    """Composition anomaly score along contig position; anomalous windows marked.

    The score is the larger of the |GC z| and |tetranucleotide z| per window.
    Background windows are drawn faint; anomalous ones are highlighted (red when
    they coincide with a protein-detected foreign insertion, amber otherwise).
    Multiple contigs are laid end-to-end (Manhattan-style) with alternating shaded
    bands and per-contig x-axis labels, so a point's contig is unambiguous."""
    def _mid(r):
        return (float(r['start']) + float(r['end'])) / 2.0
    # drop untestable / non-numeric rows (too-short contigs carry empty stats)
    comp_rows = [r for r in comp_rows if str(r.get('score', '')).strip() not in ('', 'None')]
    if not comp_rows:
        return None
    contigs = sorted({r['contig'] for r in comp_rows})
    # lay contigs end-to-end; use each contig's max window end as a length proxy.
    # One pass over the rows (a per-contig max() inside a contig loop is
    # quadratic on draft assemblies with thousands of contigs)
    ends = {}
    for r in comp_rows:
        e = float(r['end'])
        if e > ends.get(r['contig'], 0.0):
            ends[r['contig']] = e
    gap = (max(ends.values()) * 0.02) if len(contigs) > 1 else 0.0
    offset, cum = {}, 0.0
    for c in contigs:
        offset[c] = cum
        cum += ends[c] + gap
    def _x(r):
        return offset[r['contig']] + _mid(r)
    # short contig labels: strip the longest common prefix (e.g. NZ_JACVMB0100000)
    if len(contigs) > 1:
        pref = os.path.commonprefix(contigs)
        short = {c: (c[len(pref):] or c) for c in contigs}
    else:
        short = {contigs[0]: contigs[0]}

    fig = go.Figure()
    # alternating faint bands so each contig's span is visible
    for i, c in enumerate(contigs):
        if len(contigs) > 1 and i % 2 == 1:
            fig.add_vrect(x0=offset[c], x1=offset[c] + ends[c], fillcolor=_GRID,
                          opacity=0.5, line_width=0, layer='below')
    # faint per-contig score profile
    for c in contigs:
        rows = sorted((r for r in comp_rows if r['contig'] == c), key=_mid)
        fig.add_trace(go.Scatter(
            x=[_x(r) for r in rows], y=[float(r['score']) for r in rows],
            mode='lines', name=c, line=dict(color=_MUTED, width=1), opacity=0.4,
            showlegend=False, hoverinfo='skip'))
    # anomalous windows on top, coloured by tier
    for tier, color, label in (('strong', _CALL_COLORS['high'], 'anomalous + foreign hit'),
                               ('candidate', _CALL_COLORS['medium'], 'anomalous (no protein signal)')):
        rows = [r for r in comp_rows if r.get('tier') == tier]
        if not rows:
            continue
        fig.add_trace(go.Scatter(
            x=[_x(r) for r in rows], y=[float(r['score']) for r in rows],
            mode='markers', name=label,
            marker=dict(size=11, color=color, line=dict(width=1.5, color='white'), opacity=0.92),
            text=[_esc(f"{r['contig']}:{r['start']}-{r['end']}") for r in rows],
            hovertemplate='<b>%{text}</b><br>score: %{y:.2f}<extra></extra>'))
    _apply_theme(fig, 360)
    if len(contigs) > 1:
        fig.update_xaxes(title_text='contig (windows laid end-to-end)', tickmode='array',
                         tickvals=[offset[c] + ends[c] / 2 for c in contigs],
                         ticktext=[_esc(short[c]) for c in contigs], tickangle=-40,
                         tickfont=dict(size=9))
    else:
        fig.update_xaxes(title_text=_esc(f'position on {contigs[0]} (bp)'))
    fig.update_yaxes(title_text='anomaly score (max |z|)')
    return fig


# ---- HTML assembly --------------------------------------------------------

def _esc(value):
    return html.escape(str(value))


def _badge(call):
    call = (call or '').lower()
    if call not in _CALL_COLORS:
        return _esc(call)
    return f'<span class="badge badge-{call}">{_esc(call.upper())}</span>'


def _run_timestamp(run_info):
    # timestamp_utc is the current field; timestamp is kept for older outputs
    return run_info.get('timestamp_utc') or run_info.get('timestamp', '')


def _header_band(basename, run_info):
    date = _esc(str(_run_timestamp(run_info)).split('T')[0])
    meta_db = _esc(run_info.get('parameters', {}).get('metadata_format', '?'))
    version = _esc(run_info.get('alienist_version', '?'))
    bits = ' &middot; '.join(b for b in [_esc(basename), date, f'metadata: {meta_db}'] if b.strip())
    return f"""<header class="band">
  <div class="band-inner">
    <div class="brand"><span class="logo">A</span><span class="word">Alienist</span>
      <span class="tag">Foreign-sequence report</span></div>
    <div class="band-sub">{bits} <span class="ver">v{version}</span></div>
  </div>
</header>"""


def _region_call_stats(fr_rows):
    """(called_rows, total, top_call) for the unified foreign-region caller. `called`
    are high/medium regions ranked by confidence; low candidates are excluded."""
    called = [r for r in fr_rows if (r.get('call') or '').lower() in ('high', 'medium')]
    called.sort(key=lambda r: float(r.get('confidence') or 0), reverse=True)
    top = max((r.get('call', '') for r in called), key=lambda c: _CALL_RANK.get(c, 0), default='')
    return called, len(fr_rows), top


def _hero(query_rows, ins_rows, fr_rows):
    dom = dominant_organism(query_rows)
    # Lead with the unified foreign-region calls (the primary output). Fall back to the
    # protein-insertion count only when the region caller did not run (older outputs /
    # --no_foreign_regions), so a non-coding island is never headlined as "0 foreign".
    region_called, region_total, region_top = _region_call_stats(fr_rows)
    ins_foreign = [r for r in ins_rows if r.get('foreign_insertion') == 'True']
    if fr_rows:
        f_count, f_top = len(region_called), region_top
        f_noun, f_sub = 'foreign region', f'of {region_total} candidate region{"s" if region_total != 1 else ""}'
    else:
        f_count = len(ins_foreign)
        f_top = max((r.get('call', '') for r in ins_foreign), key=lambda c: _CALL_RANK.get(c, 0), default='')
        f_noun, f_sub = 'foreign insertion', ''
    if dom:
        name, bp, ncontig = dom
        rrank, conf = dominant_confidence(query_rows, name)
        conf_html = ''
        if conf:
            conf_html = f' &middot; <span class="conf conf-{_esc(conf)}">{_esc(conf)} confidence</span>'
        caveat_html = ''
        if conf and conf != 'high':
            caveat_html = (f'<div class="hero-caveat">Reliable to {_esc(rrank)}; the genus shown is the '
                           f'nearest reference-database relative. A broader database (UniRef/TrEMBL) may '
                           f'resolve it more finely.</div>')
        org_html = (f'<div class="hero-org">{_esc(name)}</div>'
                    f'<div class="hero-meta"><span class="mono">{_fmt_bp(bp)}</span> bp assigned'
                    f' &middot; {ncontig} contig{"s" if ncontig != 1 else ""}{conf_html}</div>'
                    f'{caveat_html}')
    else:
        org_html = '<div class="hero-org muted">No organism assigned</div>'
    if f_count:
        badge = _badge(f_top) if f_top else ''
        sub = f'<div class="hero-foreign-sub">highest confidence {badge}</div>' if badge else ''
        sub += f'<div class="hero-foreign-sub muted">{f_sub}</div>' if f_sub else ''
        foreign_html = (f'<div class="hero-fnum">{f_count}</div>'
                        f'<div class="hero-flabel">{f_noun}{"s" if f_count != 1 else ""} called</div>'
                        f'{sub}')
        fcls = 'flag'
    else:
        sub = f'<div class="hero-foreign-sub muted">{f_sub}</div>' if f_sub else ''
        foreign_html = (f'<div class="hero-fnum">0</div>'
                        f'<div class="hero-flabel">{f_noun}s called</div>{sub}')
        fcls = 'clear'
    return f"""<section class="hero">
  <div class="hero-primary">
    <div class="hero-kicker">Primary organism</div>
    {org_html}
  </div>
  <div class="hero-foreign {fcls}">{foreign_html}</div>
</section>"""


def _stat_cards(run_info, num_foreign_ins, num_regions_called, num_regions_total, has_regions):
    counts = run_info.get('counts', {})
    region_val = f'{num_regions_called} / {num_regions_total}' if has_regions else '-'
    cards = [
        ('Contigs', counts.get('contigs', '-'), None),
        ('Foreign regions called', region_val, 'of candidate regions' if has_regions else None),
        ('Foreign insertions', num_foreign_ins, 'protein-coding'),
        ('Organism conflicts', counts.get('conflict_contigs', '-'), 'contigs > 1 family'),
    ]
    def _card(k, v, s):
        sub = f'<div class="sub">{_esc(s)}</div>' if s else ''
        return f'<div class="card"><div class="num">{_esc(v)}</div><div class="lbl">{_esc(k)}</div>{sub}</div>'
    card_html = ''.join(_card(k, v, s) for k, v, s in cards)
    return f'<div class="cards">{card_html}</div>'


def _legend():
    chips = ''.join(f'<span class="badge badge-{c}">{c.upper()}</span>' for c in ('high', 'medium', 'low'))
    return f'<div class="legend">confidence call: {chips}</div>'


# Each evidence type in a region's "evidence" column, and the detail section that covers it.
_EVIDENCE_KEY = [
    ('insertion', 'a foreign protein inserted into a host gene', 'Foreign insertions'),
    ('conflict', 'a region assigned to a different family than its host', 'Organism conflicts'),
    ('composition', 'compositionally atypical DNA overlapping a protein hit', 'Compositional anomaly scan'),
    ('unassigned', 'compositionally atypical DNA with no protein hit', 'Compositional anomaly scan'),
    ('mobility', 'overlaps a mobility gene (integrase / transposase / phage)', 'Foreign insertions'),
]


def _evidence_key():
    rows = ''.join(
        f'<div class="ekey-row"><span class="ekey-tag">{_esc(tag)}</span>'
        f'<span class="ekey-desc">{_esc(desc)}</span>'
        f'<span class="ekey-sec">&rarr; {_esc(sec)}</span></div>'
        for tag, desc, sec in _EVIDENCE_KEY)
    return (f'<div class="ekey"><div class="ekey-title">Evidence types '
            f'(the <b>evidence</b> column above), and where each is detailed below:</div>{rows}</div>')


def _composition_qlookup(comp_rows):
    """Build {contig: [(start, end, q_value), ...]} from the composition scan rows."""
    lookup = {}
    for r in comp_rows:
        try:
            start = int(r['start']); end = int(r['end']); q = float(r['q_value'])
        except (KeyError, ValueError):
            continue
        lookup.setdefault(r.get('contig', ''), []).append((start, end, q))
    return lookup


def _min_overlapping_q(contig, coords_text, qlookup):
    """Smallest composition-scan q-value among windows overlapping an insertion, or None.
    This is independent compositional support for the protein-based foreign call."""
    coords = global_functions.parse_coords(coords_text)
    if coords is None:
        return None
    lo, hi = coords
    qs = [q for (s, e, q) in qlookup.get(contig, []) if not (e < lo or s > hi)]
    return min(qs) if qs else None


def _foreign_table(ins_rows, comp_rows=None):
    foreign = sorted([r for r in ins_rows if r.get('foreign_insertion') == 'True'],
                     key=lambda r: float(r.get('confidence') or 0), reverse=True)
    if not foreign:
        return ('<p class="empty">No foreign <b>protein</b> was found inserted into a host '
                'gene. This is one evidence source, not the overall verdict — foreign DNA '
                'flagged by composition or organism-conflict evidence still appears under '
                '<b>Foreign regions</b> above.</p>')
    qlookup = _composition_qlookup(comp_rows or [])
    cols = ['call', 'insertion', 'in protein', 'contig', 'position', 'donor organism',
            'confidence', 'evidence', 'mobility', 'TSD', 'GC dev', 'codon bias',
            'tax dist', 'comp. q']
    head = ''.join(f'<th>{_esc(c)}</th>' for c in cols)
    body = ''
    for r in foreign:
        q = _min_overlapping_q(r.get('ins_loci_name', ''), r.get('ins_loci_coordinates', ''), qlookup)
        q_cell = '<span class="muted">&ndash;</span>' if q is None else (
            f'<span class="qsig">{q:.3f}</span>'
            if q <= global_functions.STAT_PARAMS['composition_fdr'] else f'{q:.3f}')
        evidence = _esc(r.get('evidence', '')).replace(',', ', ')
        n_sig = _esc(r.get('n_signals', ''))
        mob = _esc(r.get('mobility_evidence', ''))
        mob_cell = f'<span class="mobility">{mob}</span>' if mob else '<span class="muted">&ndash;</span>'
        cells = [
            _badge(r.get('call', '')),
            f'<span class="mono">{_esc(r.get("ins_name", ""))}</span>',
            f'<span class="mono">{_esc(r.get("ins_site", ""))}</span>',
            f'<span class="mono">{_esc(r.get("ins_loci_name", ""))}</span>',
            f'<span class="mono">{_esc(r.get("ins_loci_coordinates", ""))}</span>',
            _esc(r.get('ins_organism', '')),
            f'<b>{_fmt_pct(r.get("confidence"))}</b>',
            f'<span class="evidence">{evidence}</span> <span class="muted">({n_sig})</span>' if evidence else '<span class="muted">&ndash;</span>',
            mob_cell,
            (f'<span class="mono">{_esc(r.get("flank_direct_repeat", ""))} bp</span>'
             if (r.get('flank_direct_repeat', '') or '') not in ('', '0')
             else '<span class="muted">&ndash;</span>'),
            _esc(r.get('gc_deviation', '')),
            _esc(r.get('codon_bias', '')) or '<span class="muted">&ndash;</span>',
            _esc(r.get('taxonomic_distance', '')),
            q_cell,
        ]
        body += '<tr>' + ''.join(f'<td>{c}</td>' for c in cells) + '</tr>'
    return (f'<div class="legend-wrap">{_legend()}</div>'
            f'<div class="tablewrap"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>')


def _conflicts_table(conflict_rows):
    if not conflict_rows:
        return ('<p class="empty">No contig was split across more than one family. This is '
                'one evidence source — foreign DNA within a single family, or shorter than a '
                'gene block, still appears under <b>Foreign regions</b> above.</p>')
    body = ''
    for r in conflict_rows:
        body += (f'<tr><td><span class="mono">{_esc(r.get("ctg", ""))}</span></td>'
                 f'<td>{_esc(r.get("families_numBPs_uniq", ""))}</td>'
                 f'<td>{_esc(r.get("genuses_numBPs_uniq", ""))}</td></tr>')
    return ('<div class="tablewrap"><table><thead><tr><th>contig</th><th>families (bp)</th>'
            f'<th>genera (bp)</th></tr></thead><tbody>{body}</tbody></table></div>')


def _nonhost_cell(taxon, bp):
    """A non-host match below a region's top match, with its estimated overlap."""
    if not taxon:
        return '<span class="muted">&ndash;</span>'
    return f'{_esc(taxon)} <span class="muted">(~{_esc(bp)} bp)</span>'


def _region_taxonomy_table(region_rows):
    """Nucleotide-layer (sourmash) classification of flagged regions."""
    classified = [r for r in region_rows if r.get('reason') == 'ok' and r.get('assigned_taxon')]
    if not classified:
        return ''
    classified.sort(key=lambda r: r.get('host_relation') != 'foreign')  # foreign first
    cols = ['contig', 'region', 'length', 'source', 'assigned organism', 'fraction of reference', 'shared bp', 'vs host',
            'smaller non-host match']
    head = ''.join(f'<th>{_esc(c)}</th>' for c in cols)
    body = ''
    for r in classified:
        rel = r.get('host_relation', '')
        rel_cell = ('<span class="badge badge-high">FOREIGN</span>' if rel == 'foreign'
                    else f'<span class="muted">{_esc(rel)}</span>')
        cells = [
            f'<span class="mono">{_esc(r.get("contig",""))}</span>',
            f'<span class="mono">{_esc(r.get("start",""))}&ndash;{_esc(r.get("end",""))}</span>',
            _esc(r.get('length', '')),
            f'<span class="muted">{_esc(r.get("sources",""))}</span>',
            _esc(r.get('assigned_taxon', '')),
            _esc(r.get('f_match', '')),
            _esc(r.get('match_bp', '')),
            rel_cell,
            _nonhost_cell(r.get('nonhost_taxon', ''), r.get('nonhost_bp', '')),
        ]
        body += '<tr>' + ''.join(f'<td>{c}</td>' for c in cells) + '</tr>'
    return (f'<h2>Foreign DNA by nucleotide layer</h2>'
            f'<p class="cap-sub">Regions with no usable protein hit, named by sourmash k-mer matching '
            f'against the nucleotide reference — the non-coding blind spot.</p>'
            f'<div class="tablewrap"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>')


def _foreign_regions_table(region_rows):
    """The unified foreign-region caller: every candidate foreign region ranked by
    fused confidence, whatever evidence supports it (insertion, conflict, composition,
    unassigned, mobility)."""
    if not region_rows:
        return ''      # the region caller did not run (older output / --no_foreign_regions)
    called = [r for r in region_rows if (r.get('call') or '').lower() in ('high', 'medium')]
    n_low = len(region_rows) - len(called)
    intro = ('<h2>Foreign regions</h2>'
             '<p class="cap-sub">The primary result. Each region fuses one or more lines of '
             'evidence — gene insertions, organism conflicts, compositional anomalies, mobility '
             'genes — into a single ranked call, including foreign DNA that does not interrupt a '
             'single gene. The <b>evidence</b> column shows what flagged each region; the '
             '<b>Evidence detail</b> sections below break down each source. '
             f'Showing the <b>{len(called)}</b> high/medium call(s); {n_low} low-confidence '
             'candidate(s) (mostly uncorroborated compositional anomalies) are omitted.</p>')
    if not called:
        return intro + ('<p class="empty">No high- or medium-confidence foreign regions. '
                        f'{n_low} low-confidence candidate(s) are recorded in '
                        '<span class="mono">.foreign_regions.tsv</span>.</p>')
    called.sort(key=lambda r: float(r.get('confidence') or 0), reverse=True)
    cols = ['call', 'contig', 'position', 'length', 'evidence', 'donor', 'host family',
            'GC z', 'tetra z', 'mobility', 'TSD', 'nucleotide', 'confidence']
    head = ''.join(f'<th>{_esc(c)}</th>' for c in cols)
    body = ''
    for r in called:
        mob = _esc(r.get('mobility', ''))
        mob_cell = f'<span class="mobility">{mob}</span>' if mob else '<span class="muted">&ndash;</span>'
        donor = r.get('top_donor_organism', '') or r.get('top_donor_family', '')
        cells = [
            _badge(r.get('call', '')),
            f'<span class="mono">{_esc(r.get("contig", ""))}</span>',
            f'<span class="mono">{_esc(r.get("start", ""))}&ndash;{_esc(r.get("end", ""))}</span>',
            _esc(r.get('length', '')),
            f'<span class="evidence">{_esc((r.get("evidence_types", "") or "").replace(",", ", "))}</span>',
            _esc(donor) or '<span class="muted">&ndash;</span>',
            _esc(r.get('host_family', '')),
            _esc(r.get('gc_z', '')), _esc(r.get('tetra_z', '')),
            mob_cell,
            ('<span class="mono">yes</span>' if (r.get('tsd', '') or '').strip() == 'yes'
             else '<span class="muted">&ndash;</span>'),
            (f'{_esc(r.get("nucleotide_taxon", ""))} '
             f'<span class="muted">({_esc(r.get("nucleotide_relation", ""))})</span>'
             + (f'<br>also {_nonhost_cell(r.get("nucleotide_nonhost_taxon", ""), r.get("nucleotide_nonhost_bp", ""))}'
                if r.get('nucleotide_nonhost_taxon', '') else '')
             if r.get('nucleotide_taxon', '') else '<span class="muted">&ndash;</span>'),
            f'<b>{_fmt_pct(r.get("confidence"))}</b>',
        ]
        body += '<tr>' + ''.join(f'<td>{c}</td>' for c in cells) + '</tr>'
    return (intro
            + f'<div class="legend-wrap">{_legend()}</div>'
            + f'<div class="tablewrap"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'
            + _evidence_key())


def _methods_panel():
    """Methods, glossary and caveats, so the report's numbers are read in context."""
    P = global_functions.STAT_PARAMS
    glossary = [
        ('Confidence',
         f'A heuristic evidence index in 0&ndash;1 (NOT a probability) blending taxonomic '
         f'distance, compositional deviation, and identification quality over the signals '
         f'actually available for an insertion. Calls: <b>high</b> &ge; {P["confidence_high"]}, '
         f'<b>medium</b> &ge; {P["confidence_medium"]}, else <b>low</b>.'),
        ('Evidence / signals',
         'Which of the three components contributed to an insertion\'s score, and how many. '
         'Missing signals are dropped and the remaining weights renormalised &mdash; a sparse-evidence '
         'insertion is never silently imputed toward a favourable value.'),
        ('Taxonomic distance',
         'Separation of the host and the inserted protein\'s lineages (0 = same lineage, '
         '~1 = divergent at the root).'),
        ('Mobility evidence',
         'Set when the inserted protein is HGT machinery (integrase, transposase, recombinase, '
         'phage or conjugation). After IslandPath-DIMOB/GIHunter, a compositional or positional '
         'anomaly that also carries a mobility gene is a far stronger genomic-island call, so it '
         'promotes the foreign call even within the host family.'),
        ('Nucleotide layer',
         'Optional sourmash (k-mer MinHash) classification of flagged regions that have no usable '
         'protein hit — the non-coding blind spot. Names the best-matching organism per region '
         'and flags it foreign when it shares no taxon with the host. Database-bound (it can only '
         'name what the reference contains) and weaker on very short regions.'),
        ('Compositional anomaly score / q-value',
         f'The sliding-window scan robustly z-scores GC and tetranucleotide usage (median/MAD, '
         f'leave-one-out) against each contig\'s own background. A window is flagged when its '
         f'Benjamini&ndash;Hochberg <b>q-value &le; {P["composition_fdr"]}</b> (false-discovery-rate '
         f'controlled). The "comp. q" column is the smallest q among windows overlapping an insertion '
         f'&mdash; independent compositional support for a protein-based call.'),
    ]
    caveats = [
        'Confidence is a heuristic ranking aid, not a calibrated probability; thresholds are '
        'tunable (<span class="mono">alienist calibrate</span>) against a labelled benchmark.',
        'Calls depend on the reference database: a low organism-assignment confidence flags a '
        'likely reference-bias limit (the nearest relative present, not necessarily the true taxon).',
        f'Tetranucleotide signals are gated to inserts &ge; {P["tetra_min_length"]} bp; shorter '
        'inserts rely on taxonomy and identity only.',
        f'A flanking direct repeat counts as a target-site duplication (region evidence and '
        f'bonus) only at &ge; {P["tsd_min_length"]} bp; shorter repeats are reported in '
        '<span class="mono">flank_direct_repeat</span> but are common by chance.',
        'Scan windows overlap (autocorrelated), so the FDR is approximate, not exact; contigs too '
        'short to estimate a background are reported as <b>untestable</b>, not clean.',
    ]
    gloss_html = ''.join(f'<dt>{t}</dt><dd>{d}</dd>' for t, d in glossary)
    cav_html = ''.join(f'<li>{c}</li>' for c in caveats)
    return (f'<details class="methods"><summary>Methods, glossary &amp; caveats</summary>'
            f'<div class="methods-body"><dl class="glossary">{gloss_html}</dl>'
            f'<div class="caveats"><div class="caveats-h">Caveats</div><ul>{cav_html}</ul></div>'
            f'</div></details>')


def _prov_line(label, info):
    """A 'label: path (sha256:abcd1234)' provenance row, or '' when the input is absent."""
    if not isinstance(info, dict) or not info.get('path'):
        return ''
    sha = info.get('sha256')
    if sha:
        tail = f' &middot; sha256:{_esc(sha[:12])}'
    else:
        # distinguish "checksum deliberately skipped" (large input) from "no
        # provenance recorded"; without this a multi-GB database renders as if
        # checksumming had never been enabled
        skipped = info.get('sha256_skipped_reason')
        tail = f' &middot; <span class="muted">sha256 skipped: {_esc(skipped)}</span>' if skipped else ''
    return f'<div>{_esc(label)}: <span class="mono">{_esc(info["path"])}</span>{tail}</div>'


def _footer(run_info):
    version = _esc(run_info.get('alienist_version', '?'))
    ts = _esc(_run_timestamp(run_info))
    command = run_info.get('command')
    # reproducibility / provenance block: inputs + checksums, DIAMOND version,
    # calibration source and environment, so the report is self-documenting
    prov_rows = []
    if command:
        cmd = _esc(' '.join(['alienist'] + [str(c) for c in command]))
        prov_rows.append(f'<div>command: <span class="mono">{cmd}</span></div>')
    prov_rows.append(_prov_line('alignment', run_info.get('input_alignment')))
    prov_rows.append(_prov_line('metadata', run_info.get('metadata_database')))
    prov_rows.append(_prov_line('query', run_info.get('query_fasta')))
    align_prov = run_info.get('alignment_provenance') or {}
    if align_prov.get('diamond_version'):
        prov_rows.append(f'<div>DIAMOND version: {_esc(align_prov["diamond_version"])}</div>')
    env = run_info.get('environment') or {}
    if env:
        env_bits = ' &middot; '.join(_esc(f'{k}: {v}') for k, v in env.items() if v)
        if env_bits:
            prov_rows.append(f'<div>environment: {env_bits}</div>')
    if run_info.get('execution_mode'):
        prov_rows.append(f'<div>execution: {_esc(run_info["execution_mode"])}</div>')
    prov_rows = [r for r in prov_rows if r]
    details = ''
    if prov_rows:
        details = ('<details class="runinfo"><summary>Run details &amp; provenance</summary>'
                   f'<div class="prov">{"".join(prov_rows)}</div></details>')
    return f'<footer class="foot">{details}<div>Generated by Alienist v{version} &middot; {ts}</div></footer>'


# Inline indigo "P" shield favicon (avoids a favicon 404, keeps the file self-contained)
_FAVICON = ('data:image/svg+xml,'
            "%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 64 64'%3E"
            "%3Crect width='64' height='64' rx='14' fill='%234f46e5'/%3E"
            "%3Ctext x='32' y='44' font-size='38' font-family='Arial' font-weight='700'"
            " fill='white' text-anchor='middle'%3EA%3C/text%3E%3C/svg%3E")


_CSS = f"""
:root{{--accent:{_ACCENT};--accent-dark:{_ACCENT_DARK};--ink:{_INK};--muted:{_MUTED};
  --border:#e2e8f0;--bg:#f8fafc;--surface:#fff;--high:{_CALL_COLORS['high']};
  --med:{_CALL_COLORS['medium']};--low:{_CALL_COLORS['low']};
  /* AA-contrast badge fill for the amber "medium" call (white text needs >=4.5:1) */
  --med-badge:#b45309;
  /* type + spacing scale for consistent vertical rhythm */
  --fs-xs:11px;--fs-sm:12px;--fs-md:13px;--fs-base:15px;--fs-lg:21px;--fs-xl:27px;--fs-xxl:38px;
  --sp-1:4px;--sp-2:8px;--sp-3:12px;--sp-4:16px;--sp-5:24px;--sp-6:32px}}
*{{box-sizing:border-box}}
body{{font-family:{_FONT};margin:0;background:var(--bg);color:var(--ink);
  -webkit-font-smoothing:antialiased;line-height:1.5}}
.mono{{font-family:{_MONO};font-size:.92em}}
.wrap{{max-width:1100px;margin:0 auto;padding:0 24px 56px}}
.band{{background:linear-gradient(120deg,var(--accent-dark),var(--accent));color:#fff}}
.band-inner{{max-width:1100px;margin:0 auto;padding:22px 24px 50px}}
.brand{{display:flex;align-items:center;gap:10px}}
.logo{{display:inline-grid;place-items:center;width:30px;height:30px;border-radius:8px;
  background:rgba(255,255,255,.16);font-weight:800;font-size:18px}}
.word{{font-size:21px;font-weight:700;letter-spacing:.3px}}
.tag{{margin-left:6px;padding-left:12px;border-left:1px solid rgba(255,255,255,.35);
  font-size:14px;color:rgba(255,255,255,.92)}}
.band-sub{{margin-top:7px;font-size:13px;color:rgba(255,255,255,.82)}}
.band-sub .ver{{font-family:{_MONO};opacity:.85}}
.hero{{display:grid;grid-template-columns:1fr auto;gap:16px;margin-top:-30px}}
.hero-primary,.hero-foreign{{background:var(--surface);border:1px solid var(--border);
  border-radius:14px;padding:20px 22px;box-shadow:0 6px 24px rgba(15,23,42,.06)}}
.hero-primary{{position:relative}}
.hero-primary::before{{content:"";position:absolute;left:0;top:14px;bottom:14px;width:4px;
  border-radius:4px;background:var(--accent)}}
.hero-kicker{{text-transform:uppercase;letter-spacing:.08em;font-size:11px;font-weight:700;
  color:var(--muted);margin-left:12px}}
.hero-org{{font-size:27px;font-weight:700;margin:4px 0 2px 12px}}
.hero-org.muted{{color:var(--muted);font-weight:600}}
.hero-meta{{color:var(--muted);font-size:13px;margin-left:12px}}
.conf{{font-weight:700;text-transform:capitalize}}
.conf-high{{color:#15803d}}
.conf-medium{{color:#b45309}}
.conf-low{{color:#b91c1c}}
.hero-caveat{{margin:6px 0 0 12px;font-size:12px;color:var(--muted);max-width:560px;
  border-left:3px solid #fcd34d;padding-left:9px;line-height:1.45}}
.hero-foreign{{min-width:190px;text-align:center;display:flex;flex-direction:column;
  align-items:center;justify-content:center}}
.hero-foreign.flag{{border-color:#fecaca;background:#fff5f5}}
.hero-fnum{{font-size:38px;font-weight:800;line-height:1;color:var(--ink)}}
.hero-foreign.flag .hero-fnum{{color:var(--high)}}
.hero-flabel{{color:var(--muted);font-size:12px;margin-top:4px}}
.hero-foreign-sub{{margin-top:8px;font-size:12px;color:var(--muted)}}
h2{{font-size:16px;margin:30px 0 10px;color:var(--ink);letter-spacing:.2px}}
h3{{font-size:14px;margin:22px 0 2px;color:var(--ink);display:flex;align-items:center;gap:8px}}
h2.evsec{{margin-top:38px;padding-top:14px;border-top:2px solid var(--border);
  text-transform:uppercase;letter-spacing:.06em;font-size:13px;color:var(--muted)}}
.evtag{{font-size:10px;font-weight:700;text-transform:uppercase;letter-spacing:.04em;
  color:var(--accent);background:#eef2ff;border-radius:999px;padding:2px 8px}}
.ekey{{margin:10px 0 4px;background:var(--surface);border:1px solid var(--border);
  border-radius:12px;padding:12px 14px;box-shadow:0 1px 2px rgba(15,23,42,.04)}}
.ekey-title{{font-size:12px;color:var(--muted);margin-bottom:8px}}
.ekey-row{{display:grid;grid-template-columns:110px 1fr auto;gap:10px;align-items:baseline;
  padding:3px 0;font-size:12px;border-top:1px solid #f1f5f9}}
.ekey-row:first-of-type{{border-top:0}}
.ekey-tag{{font-family:{_MONO};font-weight:700;color:var(--ink)}}
.ekey-desc{{color:#334155}}
.ekey-sec{{color:var(--muted);white-space:nowrap;font-size:11px}}
.cards{{display:flex;gap:12px;flex-wrap:wrap;margin-top:18px}}
.card{{flex:1;min-width:130px;background:var(--surface);border:1px solid var(--border);
  border-radius:12px;padding:15px 18px;box-shadow:0 1px 2px rgba(15,23,42,.04)}}
.card .num{{font-size:25px;font-weight:700}}
.card .lbl{{color:var(--muted);font-size:12px;margin-top:3px;font-weight:600}}
.card .sub{{color:var(--muted);font-size:11px;margin-top:1px;opacity:.75}}
.panel{{background:var(--surface);border:1px solid var(--border);border-radius:12px;
  padding:16px 16px 8px;margin-top:14px;box-shadow:0 1px 2px rgba(15,23,42,.04);overflow:hidden}}
.cap{{font-size:15px;font-weight:600;color:var(--ink);letter-spacing:.2px}}
.cap-sub{{font-size:12px;color:var(--muted);margin:2px 0 4px}}
.legend-wrap{{display:flex;justify-content:flex-end;margin-bottom:8px}}
.legend{{font-size:12px;color:var(--muted);display:flex;align-items:center;gap:6px}}
.tablewrap{{overflow-x:auto;border:1px solid var(--border);border-radius:12px;background:var(--surface)}}
table{{border-collapse:collapse;width:100%;font-size:13px}}
th,td{{text-align:left;padding:9px 12px;border-bottom:1px solid #f1f5f9;white-space:nowrap}}
th{{background:#f8fafc;color:var(--muted);font-weight:600;text-transform:uppercase;
  letter-spacing:.04em;font-size:11px;position:sticky;top:0}}
tbody tr:nth-child(even){{background:#fbfcfe}}
tbody tr:hover{{background:#f5f7ff}}
td:last-child,th:last-child{{padding-right:14px}}
.badge{{display:inline-block;padding:2px 9px;border-radius:999px;font-size:11px;font-weight:700;
  letter-spacing:.03em;color:#fff}}
.badge-high{{background:var(--high)}} .badge-medium{{background:var(--med-badge)}}
.badge-low{{background:var(--low)}}
.muted{{color:var(--muted)}}
.evidence{{font-size:var(--fs-sm)}}
.mobility{{display:inline-block;padding:1px 7px;border-radius:999px;font-size:var(--fs-xs);
  font-weight:700;background:#ede9fe;color:#5b21b6}}
.qsig{{color:#15803d;font-weight:700}}
.empty{{color:var(--muted);background:var(--surface);border:1px dashed var(--border);
  border-radius:12px;padding:18px;text-align:center;font-size:var(--fs-md)}}
.methods{{background:var(--surface);border:1px solid var(--border);border-radius:12px;
  padding:var(--sp-3) var(--sp-4);box-shadow:0 1px 2px rgba(15,23,42,.04)}}
.methods summary{{cursor:pointer;font-weight:600;color:var(--ink);font-size:var(--fs-base)}}
.methods-body{{margin-top:var(--sp-3)}}
.glossary{{margin:0;display:grid;grid-template-columns:160px 1fr;gap:var(--sp-2) var(--sp-4)}}
.glossary dt{{font-weight:700;color:var(--ink);font-size:var(--fs-md)}}
.glossary dd{{margin:0;color:#334155;font-size:var(--fs-md);line-height:1.5}}
.caveats{{margin-top:var(--sp-4);border-top:1px solid var(--border);padding-top:var(--sp-3)}}
.caveats-h{{text-transform:uppercase;letter-spacing:.06em;font-size:var(--fs-xs);font-weight:700;
  color:var(--muted);margin-bottom:var(--sp-2)}}
.caveats ul{{margin:0;padding-left:18px;color:#334155;font-size:var(--fs-md);line-height:1.55}}
.caveats li{{margin-bottom:var(--sp-1)}}
.foot{{margin-top:var(--sp-6);padding-top:18px;border-top:1px solid var(--border);
  color:var(--muted);font-size:var(--fs-sm)}}
.runinfo{{margin-bottom:10px}} .runinfo summary{{cursor:pointer;color:var(--accent)}}
.runinfo pre{{background:#0f172a;color:#e2e8f0;padding:12px 14px;border-radius:10px;
  overflow-x:auto;font-size:var(--fs-sm);margin:8px 0 0}}
.prov{{margin:8px 0 0;font-size:var(--fs-sm);color:var(--muted);line-height:1.7;word-break:break-all}}
@media(max-width:640px){{.hero{{grid-template-columns:1fr}}
  .glossary{{grid-template-columns:1fr;gap:2px var(--sp-2)}}
  .glossary dt{{margin-top:var(--sp-2)}}}}
@media print{{
  body{{background:#fff}}
  .wrap{{max-width:none;padding:0 12px}}
  .band{{-webkit-print-color-adjust:exact;print-color-adjust:exact}}
  .panel,.card,.hero-primary,.hero-foreign,.tablewrap,.methods{{box-shadow:none;
    break-inside:avoid;page-break-inside:avoid}}
  .methods[open],details{{break-inside:avoid}}
  .methods,.runinfo{{border:1px solid var(--border)}}
  details:not([open]) > *:not(summary){{display:revert}}
  h2{{break-after:avoid}}
  tbody tr:hover{{background:none}}
}}
"""


def build_report(input_dir, basename, output_path, offline=True):
    """Build the HTML report. Returns the output path. Raises ImportError if plotly is missing.
    offline=True (default) embeds plotly.js for a fully self-contained, network-free file."""
    try:
        import plotly.graph_objects as go
    except ImportError as e:
        raise ImportError('plotly is required for the report (install with: pip install "alienist[report]")') from e

    # a typo'd basename/input_dir must not produce a valid-looking empty report:
    # require the core parse output before rendering anything
    core_output = os.path.join(input_dir, basename + '.query.tsv')
    if not os.path.exists(core_output):
        raise FileNotFoundError(
            f'no parse outputs found for basename {basename!r} in {input_dir!r} '
            f'(expected {core_output}); check --input and --basename')

    query_rows = read_tsv(core_output)
    ins_rows = read_tsv(os.path.join(input_dir, basename + '.ins.tsv'))
    conflict_rows = read_tsv(os.path.join(input_dir, basename + '.query_conflicts.tsv'))
    run_info = read_json(os.path.join(input_dir, basename + '.run_info.json'))
    # optional: composition anomaly scan (only present when parse was run with --composition_scan)
    comp_path = os.path.join(input_dir, basename + '.composition.tsv')
    comp_rows = read_tsv(comp_path) if os.path.exists(comp_path) else []
    # optional: nucleotide-layer region taxonomy (only with `alienist classify`)
    rtax_path = os.path.join(input_dir, basename + '.region_taxonomy.tsv')
    rtax_rows = read_tsv(rtax_path) if os.path.exists(rtax_path) else []
    # unified foreign-region caller (present unless parse was run with --no_foreign_regions)
    fr_path = os.path.join(input_dir, basename + '.foreign_regions.tsv')
    fr_rows = read_tsv(fr_path) if os.path.exists(fr_path) else []

    num_foreign = sum(1 for r in ins_rows if r.get('foreign_insertion') == 'True')
    num_regions_called = sum(1 for r in fr_rows if (r.get('call') or '').lower() in ('high', 'medium'))

    # figures: the first emitted one bundles plotly.js (inline if offline, else CDN).
    # Titles are rendered as HTML captions (consistent typography, no clipping on narrow screens).
    config = {'displayModeBar': False, 'responsive': True}
    charts = []
    if query_rows:
        charts.append(('Organism composition',
                       'Assigned base pairs per organism (top 20).',
                       _composition_figure(go, query_rows)))
    if ins_rows:
        charts.append(('Insertion confidence vs taxonomic distance',
                       'Each identified insertion; shaded bands mark the high '
                       f"(≥{global_functions.STAT_PARAMS['confidence_high']:.2f}) and medium "
                       f"(≥{global_functions.STAT_PARAMS['confidence_medium']:.2f}) calls.",
                       _confidence_figure(go, ins_rows)))
        charts.append(('Insertion locations along contigs',
                       'Position of each identified insertion on its contig.',
                       _location_figure(go, ins_rows)))
    if any(r.get('anomalous') == 'True' for r in comp_rows):
        charts.append(('Compositional anomaly scan',
                       'Sliding-window GC/tetranucleotide anomaly score; highlighted windows deviate from '
                       'the contig background, independent of protein hits. Contigs are laid end-to-end '
                       '(alternating shaded bands, labelled on the x-axis); hover for the exact contig and position.',
                       _composition_track_figure(go, comp_rows)))

    charts = [c for c in charts if c[2] is not None]
    panels = ''
    for i, (caption, desc, fig) in enumerate(charts):
        include = (True if offline else 'cdn') if i == 0 else False
        fig_html = fig.to_html(full_html=False, include_plotlyjs=include, config=config)
        panels += (f'<div class="panel"><div class="cap">{_esc(caption)}</div>'
                   f'<div class="cap-sub">{_esc(desc)}</div>{fig_html}</div>')

    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<link rel="icon" href="{_FAVICON}">
<title>Alienist report &mdash; {_esc(basename)}</title>
<style>{_CSS}</style></head>
<body>
{_header_band(basename, run_info)}
<div class="wrap">
{_hero(query_rows, ins_rows, fr_rows)}
{_stat_cards(run_info, num_foreign, num_regions_called, len(fr_rows), bool(fr_rows))}
{_foreign_regions_table(fr_rows)}
<h2 class="evsec">Evidence detail</h2>
<p class="cap-sub">Everything below is the evidence behind the <b>Foreign regions</b> above.
Each source detects a different kind of signal, so a section reporting nothing is normal —
a region is usually flagged by only one or two of them, not all.</p>
{panels}
<h3>Foreign insertions <span class="evtag">protein-coding</span></h3>
<p class="cap-sub">A foreign protein found inserted into a host gene (the DIAMOND path).</p>
{_foreign_table(ins_rows, comp_rows)}
<h3>Organism conflicts <span class="evtag">split assignment</span></h3>
<p class="cap-sub">Contigs assigned to more than one family — a block that came from elsewhere.</p>
{_conflicts_table(conflict_rows)}
{_region_taxonomy_table(rtax_rows)}
<h2>Methods &amp; interpretation</h2>
{_methods_panel()}
{_footer(run_info)}
</div></body></html>
"""
    tmp_output = output_path + '.tmp'
    with open(tmp_output, 'w', encoding='utf-8') as fo:
        fo.write(page)
    os.replace(tmp_output, output_path)
    return output_path


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')

    argparser = argparse.ArgumentParser(description=software_description)
    argparser.add_argument('-i', '--input', required=True, help='Path to the parse output directory')
    argparser.add_argument('-b', '--basename', required=False, default='out', help='Basename of the parse outputs (default: "out")')
    argparser.add_argument('-o', '--output', required=False, default=None, help='Output HTML path (default: <input>/<basename>.report.html)')
    argparser.add_argument('--cdn', required=False, default=False, action='store_true', help='Load plotly.js from a CDN instead of embedding it (smaller file, requires network to view). Default: fully self-contained, offline')
    args = argparser.parse_args(argv)

    if not os.path.isdir(args.input):
        log.error(f'Input directory not found: {args.input}')
        return 1
    output_path = args.output or os.path.join(args.input, args.basename + '.report.html')
    os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)

    try:
        build_report(args.input, args.basename, output_path, offline=not args.cdn)
    except (ImportError, FileNotFoundError) as e:
        log.error(str(e))
        return 1
    log.info(f'Report written to {output_path}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
