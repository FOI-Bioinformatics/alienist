#!/usr/bin/env python3
"""Generate a self-contained HTML report from a ProPol parse run.

Reads the per-run output files written by `parse` (`.query.tsv`, `.ins.tsv`,
`.query_conflicts.tsv`, `.run_info.json`, `.summary.txt`) and renders an
interactive HTML report with:
  - a provenance/summary header,
  - organism composition by assigned base pairs,
  - a foreign-insertion confidence view (taxonomic distance vs confidence),
  - an insertion location map per contig,
  - tables of foreign insertions and organism conflicts.

Plotly is an optional dependency (install with `pip install propol[report]`).
"""

import argparse
import os
import sys
import json
import csv
import html
import logging

software_description = '''
                        Render an interactive HTML report from a ProPol parse output directory.
                        '''

log = logging.getLogger('propol.report')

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

def read_tsv(path):
    """Read a TSV with a header row into a list of dicts (empty if missing)."""
    if not os.path.exists(path):
        return []
    with open(path) as fo:
        return list(csv.DictReader(fo, delimiter='\t'))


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
    try:
        return int(str(coord_str).split('-')[0])
    except (ValueError, IndexError):
        return 0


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
        x=bps, y=names, orientation='h',
        marker=dict(color=[fam_colors[f] for f in families],
                    line=dict(width=0)),
        customdata=[[fam, _fmt_bp(bp)] for fam, bp in zip(families, bps)],
        hovertemplate='<b>%{y}</b><br>family: %{customdata[0]}<br>%{customdata[1]} bp<extra></extra>'))
    _apply_theme(fig, max(220, 34 * len(names) + 80))
    fig.update_layout(yaxis=dict(autorange='reversed'), bargap=0.35, showlegend=False)
    fig.update_xaxes(title_text='assigned base pairs')
    return fig


def _confidence_figure(go, ins_rows):
    fig = go.Figure()
    # threshold guide lines / bands for the call levels
    fig.add_hrect(y0=0.66, y1=1.02, fillcolor=_CALL_COLORS['high'], opacity=0.05, line_width=0, layer='below')
    fig.add_hrect(y0=0.40, y1=0.66, fillcolor=_CALL_COLORS['medium'], opacity=0.05, line_width=0, layer='below')
    for thr, label, color in ((0.66, 'high', _CALL_COLORS['high']), (0.40, 'medium', _CALL_COLORS['medium'])):
        fig.add_hline(y=thr, line=dict(color=color, width=1, dash='dot'),
                      annotation_text=f'{label} ≥ {thr:.2f}', annotation_position='top left',
                      annotation_font=dict(size=10, color=color))
    for call in ('high', 'medium', 'low'):
        rows = [r for r in ins_rows if r.get('call') == call]
        if not rows:
            continue
        fig.add_trace(go.Scatter(
            x=[float(r.get('taxonomic_distance') or 0) for r in rows],
            y=[float(r.get('confidence') or 0) for r in rows],
            mode='markers', name=call,
            marker=dict(size=13, color=_CALL_COLORS[call], line=dict(width=1.5, color='white'), opacity=0.92),
            text=[f"{r.get('ins_name')} in {r.get('ins_site')} ({r.get('ins_loci_name')})" for r in rows],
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
            y=[r.get('ins_loci_name', '') for r in rows],
            mode='markers', name=call,
            marker=dict(size=14, symbol='diamond', color=_CALL_COLORS[call], line=dict(width=1.5, color='white')),
            text=[r.get('ins_name', '') for r in rows],
            hovertemplate='<b>%{text}</b><br>contig: %{y}<br>position: %{x}<extra></extra>'))
    _apply_theme(fig, max(220, 32 * len({r.get('ins_loci_name') for r in ins_rows}) + 80))
    fig.update_xaxes(title_text='contig position (bp)')
    fig.update_yaxes(title_text='contig')
    return fig


def _composition_track_figure(go, comp_rows):
    """Composition anomaly score along contig position; anomalous windows marked.

    The score is the larger of the |GC z| and |tetranucleotide z| per window.
    Background windows are drawn faint; anomalous ones are highlighted (red when
    they coincide with a protein-detected foreign insertion, amber otherwise)."""
    def _mid(r):
        return (float(r['start']) + float(r['end'])) / 2.0
    contigs = sorted({r['contig'] for r in comp_rows})
    fig = go.Figure()
    # faint background line per contig
    for ctg in contigs:
        rows = sorted((r for r in comp_rows if r['contig'] == ctg), key=_mid)
        fig.add_trace(go.Scatter(
            x=[_mid(r) for r in rows], y=[float(r['score']) for r in rows],
            mode='lines', name=ctg, line=dict(color=_GRID, width=1.5),
            showlegend=False, hoverinfo='skip'))
    # anomalous windows on top, coloured by tier
    for tier, color, label in (('strong', _CALL_COLORS['high'], 'anomalous + foreign hit'),
                               ('candidate', _CALL_COLORS['medium'], 'anomalous (no protein signal)')):
        rows = [r for r in comp_rows if r.get('tier') == tier]
        if not rows:
            continue
        fig.add_trace(go.Scatter(
            x=[_mid(r) for r in rows], y=[float(r['score']) for r in rows],
            mode='markers', name=label,
            marker=dict(size=11, color=color, line=dict(width=1.5, color='white'), opacity=0.92),
            text=[f"{r['contig']}:{r['start']}-{r['end']}" for r in rows],
            hovertemplate='<b>%{text}</b><br>score: %{y:.2f}<extra></extra>'))
    _apply_theme(fig, 360)
    fig.update_xaxes(title_text='contig position (bp)')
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


def _header_band(basename, run_info):
    date = _esc(str(run_info.get('timestamp', '')).split('T')[0])
    meta_db = _esc(run_info.get('parameters', {}).get('metadata_format', '?'))
    version = _esc(run_info.get('propol_version', '?'))
    bits = ' &middot; '.join(b for b in [_esc(basename), date, f'metadata: {meta_db}'] if b.strip())
    return f"""<header class="band">
  <div class="band-inner">
    <div class="brand"><span class="logo">P</span><span class="word">ProPol</span>
      <span class="tag">Foreign-sequence report</span></div>
    <div class="band-sub">{bits} <span class="ver">v{version}</span></div>
  </div>
</header>"""


def _hero(query_rows, ins_rows):
    dom = dominant_organism(query_rows)
    foreign = [r for r in ins_rows if r.get('foreign_insertion') == 'True']
    top_call = max((r.get('call', '') for r in foreign), key=lambda c: _CALL_RANK.get(c, 0), default='')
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
    if foreign:
        badge = _badge(top_call) if top_call else ''
        call_line = f'<div class="hero-foreign-sub">highest confidence {badge}</div>'
        foreign_html = (f'<div class="hero-fnum">{len(foreign)}</div>'
                        f'<div class="hero-flabel">foreign insertion{"s" if len(foreign) != 1 else ""}</div>'
                        f'{call_line}')
        fcls = 'flag'
    else:
        foreign_html = '<div class="hero-fnum">0</div><div class="hero-flabel">foreign insertions</div>'
        fcls = 'clear'
    return f"""<section class="hero">
  <div class="hero-primary">
    <div class="hero-kicker">Primary organism</div>
    {org_html}
  </div>
  <div class="hero-foreign {fcls}">{foreign_html}</div>
</section>"""


def _stat_cards(run_info, num_foreign):
    counts = run_info.get('counts', {})
    cards = [
        ('Contigs', counts.get('contigs', '-')),
        ('Foreign insertions', num_foreign),
        ('Large insertions', counts.get('large_insertions_identified', '-')),
        ('Conflict contigs', counts.get('conflict_contigs', '-')),
    ]
    card_html = ''.join(
        f'<div class="card"><div class="num">{_esc(v)}</div><div class="lbl">{_esc(k)}</div></div>'
        for k, v in cards)
    return f'<div class="cards">{card_html}</div>'


def _legend():
    chips = ''.join(f'<span class="badge badge-{c}">{c.upper()}</span>' for c in ('high', 'medium', 'low'))
    return f'<div class="legend">confidence call: {chips}</div>'


def _foreign_table(ins_rows):
    foreign = sorted([r for r in ins_rows if r.get('foreign_insertion') == 'True'],
                     key=lambda r: float(r.get('confidence') or 0), reverse=True)
    if not foreign:
        return '<p class="empty">No foreign insertions detected.</p>'
    cols = ['call', 'insertion', 'in protein', 'contig', 'position', 'donor organism',
            'confidence', 'GC dev', 'tax dist']
    head = ''.join(f'<th>{_esc(c)}</th>' for c in cols)
    body = ''
    for r in foreign:
        cells = [
            _badge(r.get('call', '')),
            f'<span class="mono">{_esc(r.get("ins_name", ""))}</span>',
            f'<span class="mono">{_esc(r.get("ins_site", ""))}</span>',
            f'<span class="mono">{_esc(r.get("ins_loci_name", ""))}</span>',
            f'<span class="mono">{_esc(r.get("ins_loci_coordinates", ""))}</span>',
            _esc(r.get('ins_organism', '')),
            f'<b>{_fmt_pct(r.get("confidence"))}</b>',
            _esc(r.get('gc_deviation', '')),
            _esc(r.get('taxonomic_distance', '')),
        ]
        body += '<tr>' + ''.join(f'<td>{c}</td>' for c in cells) + '</tr>'
    return (f'<div class="legend-wrap">{_legend()}</div>'
            f'<div class="tablewrap"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>')


def _conflicts_table(conflict_rows):
    if not conflict_rows:
        return '<p class="empty">No organism conflicts detected.</p>'
    body = ''
    for r in conflict_rows:
        body += (f'<tr><td><span class="mono">{_esc(r.get("ctg", ""))}</span></td>'
                 f'<td>{_esc(r.get("families_numBPs_uniq", ""))}</td>'
                 f'<td>{_esc(r.get("genuses_numBPs_uniq", ""))}</td></tr>')
    return ('<div class="tablewrap"><table><thead><tr><th>contig</th><th>families (bp)</th>'
            f'<th>genera (bp)</th></tr></thead><tbody>{body}</tbody></table></div>')


def _footer(run_info):
    version = _esc(run_info.get('propol_version', '?'))
    ts = _esc(run_info.get('timestamp', ''))
    command = run_info.get('command')
    details = ''
    if command:
        cmd = _esc(' '.join(['propol'] + [str(c) for c in command]))
        details = (f'<details class="runinfo"><summary>Run details</summary>'
                   f'<pre class="mono">{cmd}</pre></details>')
    return f'<footer class="foot">{details}<div>Generated by ProPol v{version} &middot; {ts}</div></footer>'


# Inline indigo "P" shield favicon (avoids a favicon 404, keeps the file self-contained)
_FAVICON = ('data:image/svg+xml,'
            "%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 64 64'%3E"
            "%3Crect width='64' height='64' rx='14' fill='%234f46e5'/%3E"
            "%3Ctext x='32' y='44' font-size='38' font-family='Arial' font-weight='700'"
            " fill='white' text-anchor='middle'%3EP%3C/text%3E%3C/svg%3E")


_CSS = f"""
:root{{--accent:{_ACCENT};--accent-dark:{_ACCENT_DARK};--ink:{_INK};--muted:{_MUTED};
  --border:#e2e8f0;--bg:#f8fafc;--surface:#fff;--high:{_CALL_COLORS['high']};
  --med:{_CALL_COLORS['medium']};--low:{_CALL_COLORS['low']}}}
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
.cards{{display:flex;gap:12px;flex-wrap:wrap;margin-top:18px}}
.card{{flex:1;min-width:130px;background:var(--surface);border:1px solid var(--border);
  border-radius:12px;padding:15px 18px;box-shadow:0 1px 2px rgba(15,23,42,.04)}}
.card .num{{font-size:25px;font-weight:700}}
.card .lbl{{color:var(--muted);font-size:12px;margin-top:3px}}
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
.badge-high{{background:var(--high)}} .badge-medium{{background:var(--med)}}
.badge-low{{background:var(--low)}}
.empty{{color:var(--muted);background:var(--surface);border:1px dashed var(--border);
  border-radius:12px;padding:18px;text-align:center;font-size:13px}}
.foot{{margin-top:40px;padding-top:18px;border-top:1px solid var(--border);
  color:var(--muted);font-size:12px}}
.runinfo{{margin-bottom:10px}} .runinfo summary{{cursor:pointer;color:var(--accent)}}
.runinfo pre{{background:#0f172a;color:#e2e8f0;padding:12px 14px;border-radius:10px;
  overflow-x:auto;font-size:12px;margin:8px 0 0}}
@media(max-width:640px){{.hero{{grid-template-columns:1fr}}}}
"""


def build_report(input_dir, basename, output_path, offline=False):
    """Build the HTML report. Returns the output path. Raises ImportError if plotly is missing."""
    try:
        import plotly.graph_objects as go
    except ImportError as e:
        raise ImportError('plotly is required for the report (install with: pip install "propol[report]")') from e

    query_rows = read_tsv(os.path.join(input_dir, basename + '.query.tsv'))
    ins_rows = read_tsv(os.path.join(input_dir, basename + '.ins.tsv'))
    conflict_rows = read_tsv(os.path.join(input_dir, basename + '.query_conflicts.tsv'))
    run_info = read_json(os.path.join(input_dir, basename + '.run_info.json'))
    # optional: composition anomaly scan (only present when parse was run with --composition_scan)
    comp_path = os.path.join(input_dir, basename + '.composition.tsv')
    comp_rows = read_tsv(comp_path) if os.path.exists(comp_path) else []

    num_foreign = sum(1 for r in ins_rows if r.get('foreign_insertion') == 'True')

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
                       'Each identified insertion; shaded bands mark the high (≥0.66) and medium (≥0.40) calls.',
                       _confidence_figure(go, ins_rows)))
        charts.append(('Insertion locations along contigs',
                       'Position of each identified insertion on its contig.',
                       _location_figure(go, ins_rows)))
    if any(r.get('anomalous') == 'True' for r in comp_rows):
        charts.append(('Compositional anomaly scan',
                       'Sliding-window GC/tetranucleotide anomaly score along each contig; '
                       'highlighted windows deviate from the contig background, independent of protein hits.',
                       _composition_track_figure(go, comp_rows)))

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
<title>ProPol report &mdash; {_esc(basename)}</title>
<style>{_CSS}</style></head>
<body>
{_header_band(basename, run_info)}
<div class="wrap">
{_hero(query_rows, ins_rows)}
{_stat_cards(run_info, num_foreign)}
{panels}
<h2>Foreign insertions</h2>
{_foreign_table(ins_rows)}
<h2>Organism conflicts</h2>
{_conflicts_table(conflict_rows)}
{_footer(run_info)}
</div></body></html>
"""
    with open(output_path, 'w', encoding='utf-8') as fo:
        fo.write(page)
    return output_path


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')

    argparser = argparse.ArgumentParser(description=software_description)
    argparser.add_argument('-i', '--input', required=True, help='Path to the parse output directory')
    argparser.add_argument('-b', '--basename', required=False, default='out', help='Basename of the parse outputs (default: "out")')
    argparser.add_argument('-o', '--output', required=False, default=None, help='Output HTML path (default: <input>/<basename>.report.html)')
    argparser.add_argument('--offline', required=False, default=False, action='store_true', help='Embed plotly.js for a fully self-contained file (larger). Default: load plotly.js from CDN')
    args = argparser.parse_args(argv)

    if not os.path.isdir(args.input):
        log.error(f'Input directory not found: {args.input}')
        return 1
    output_path = args.output or os.path.join(args.input, args.basename + '.report.html')

    try:
        build_report(args.input, args.basename, output_path, offline=args.offline)
    except ImportError as e:
        log.error(str(e))
        return 1
    log.info(f'Report written to {output_path}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
