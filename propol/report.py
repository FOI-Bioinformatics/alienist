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

_CALL_COLORS = {'high': '#d62728', 'medium': '#ff7f0e', 'low': '#7f7f7f'}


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


# ---- figure builders (require plotly) -------------------------------------

def _composition_figure(go, query_rows):
    comp = organism_composition(query_rows)
    items = sorted(comp.items(), key=lambda kv: kv[1]['bp'], reverse=True)[:20]
    names = [name for name, _ in items]
    bps = [d['bp'] for _, d in items]
    families = [d['family'] for _, d in items]
    fig = go.Figure(go.Bar(
        x=bps, y=names, orientation='h',
        marker=dict(color=[hash(f) % 360 for f in families], colorscale='Rainbow'),
        customdata=families,
        hovertemplate='%{y}<br>family: %{customdata}<br>%{x} bp<extra></extra>'))
    fig.update_layout(title='Organism composition (assigned bp)',
                      xaxis_title='assigned base pairs', yaxis=dict(autorange='reversed'),
                      height=max(300, 30 * len(names) + 120), margin=dict(l=10, r=10, t=50, b=40))
    return fig


def _confidence_figure(go, ins_rows):
    fig = go.Figure()
    for call in ('high', 'medium', 'low'):
        rows = [r for r in ins_rows if r.get('call') == call]
        if not rows:
            continue
        fig.add_trace(go.Scatter(
            x=[float(r.get('taxonomic_distance') or 0) for r in rows],
            y=[float(r.get('confidence') or 0) for r in rows],
            mode='markers', name=call,
            marker=dict(size=12, color=_CALL_COLORS[call], line=dict(width=1, color='white')),
            text=[f"{r.get('ins_name')} in {r.get('ins_site')} ({r.get('ins_loci_name')})" for r in rows],
            customdata=[[r.get('gc_deviation', ''), r.get('foreign_insertion', '')] for r in rows],
            hovertemplate='%{text}<br>tax dist: %{x}<br>confidence: %{y}<br>GC dev: %{customdata[0]}<br>foreign: %{customdata[1]}<extra></extra>'))
    fig.update_layout(title='Insertion confidence vs taxonomic distance',
                      xaxis_title='taxonomic distance (host vs insertion)',
                      yaxis_title='confidence', xaxis=dict(range=[-0.02, 1.02]),
                      yaxis=dict(range=[-0.02, 1.02]), height=420, margin=dict(l=10, r=10, t=50, b=40))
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
            marker=dict(size=13, symbol='diamond', color=_CALL_COLORS[call], line=dict(width=1, color='white')),
            text=[r.get('ins_name', '') for r in rows],
            hovertemplate='%{text}<br>contig: %{y}<br>position: %{x}<extra></extra>'))
    fig.update_layout(title='Insertion locations along contigs',
                      xaxis_title='contig position (bp)', yaxis_title='contig',
                      height=max(300, 28 * len({r.get('ins_loci_name') for r in ins_rows}) + 120),
                      margin=dict(l=10, r=10, t=50, b=40))
    return fig


# ---- HTML assembly --------------------------------------------------------

def _esc(value):
    return html.escape(str(value))


def _summary_header(run_info, num_foreign):
    counts = run_info.get('counts', {})
    params = run_info.get('parameters', {})
    cards = [
        ('Contigs', counts.get('contigs', '-')),
        ('Foreign insertions', num_foreign),
        ('Large insertions', counts.get('large_insertions_identified', '-')),
        ('Conflict contigs', counts.get('conflict_contigs', '-')),
    ]
    card_html = ''.join(
        f'<div class="card"><div class="num">{_esc(v)}</div><div class="lbl">{_esc(k)}</div></div>'
        for k, v in cards)
    meta = (f"version {_esc(run_info.get('propol_version', '?'))} &middot; "
            f"{_esc(run_info.get('timestamp', ''))} &middot; "
            f"metadata: {_esc(params.get('metadata_format', '?'))}")
    return f'<div class="cards">{card_html}</div><p class="meta">{meta}</p>'


def _foreign_table(ins_rows):
    foreign = sorted([r for r in ins_rows if r.get('foreign_insertion') == 'True'],
                     key=lambda r: float(r.get('confidence') or 0), reverse=True)
    if not foreign:
        return '<p>No foreign insertions detected.</p>'
    cols = [('call', 'call'), ('ins_name', 'insertion'), ('ins_site', 'in protein'),
            ('ins_loci_name', 'contig'), ('ins_loci_coordinates', 'position'),
            ('ins_organism', 'donor organism'), ('confidence', 'confidence'),
            ('gc_deviation', 'GC dev'), ('taxonomic_distance', 'tax dist')]
    head = ''.join(f'<th>{_esc(label)}</th>' for _, label in cols)
    body = ''
    for r in foreign:
        call = r.get('call', '')
        cells = ''.join(f'<td>{_esc(r.get(key, ""))}</td>' for key, _ in cols)
        body += f'<tr class="call-{_esc(call)}">{cells}</tr>'
    return f'<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>'


def _conflicts_table(conflict_rows):
    if not conflict_rows:
        return '<p>No organism conflicts detected.</p>'
    body = ''
    for r in conflict_rows:
        body += (f"<tr><td>{_esc(r.get('ctg', ''))}</td>"
                 f"<td>{_esc(r.get('families_numBPs_uniq', ''))}</td>"
                 f"<td>{_esc(r.get('genuses_numBPs_uniq', ''))}</td></tr>")
    return ('<table><thead><tr><th>contig</th><th>families (bp)</th>'
            f'<th>genera (bp)</th></tr></thead><tbody>{body}</tbody></table>')


_CSS = """
body{font-family:-apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;margin:0;background:#f6f7f9;color:#1c2530}
.wrap{max-width:1100px;margin:0 auto;padding:24px}
h1{font-size:22px;margin:0 0 2px} h2{font-size:16px;margin:28px 0 10px;color:#33414f}
.meta{color:#69788a;font-size:13px;margin:6px 0 0}
.cards{display:flex;gap:12px;flex-wrap:wrap;margin-top:14px}
.card{background:#fff;border:1px solid #e3e8ee;border-radius:10px;padding:14px 18px;min-width:120px}
.card .num{font-size:24px;font-weight:600} .card .lbl{color:#69788a;font-size:12px;margin-top:2px}
.panel{background:#fff;border:1px solid #e3e8ee;border-radius:10px;padding:8px;margin-top:12px}
table{border-collapse:collapse;width:100%;font-size:13px;background:#fff}
th,td{text-align:left;padding:7px 10px;border-bottom:1px solid #eef1f4}
th{background:#f0f3f6;color:#33414f}
tr.call-high td:first-child{color:#d62728;font-weight:600}
tr.call-medium td:first-child{color:#ff7f0e;font-weight:600}
tr.call-low td:first-child{color:#7f7f7f}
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

    num_foreign = sum(1 for r in ins_rows if r.get('foreign_insertion') == 'True')

    # figures (first one bundles plotly.js: inline if offline else from CDN)
    plotlyjs = True if offline else 'cdn'
    figures_html = []
    if query_rows:
        figures_html.append(_composition_figure(go, query_rows).to_html(
            full_html=False, include_plotlyjs=plotlyjs))
        plotlyjs = False
    if ins_rows:
        figures_html.append(_confidence_figure(go, ins_rows).to_html(
            full_html=False, include_plotlyjs=plotlyjs))
        plotlyjs = False
        figures_html.append(_location_figure(go, ins_rows).to_html(
            full_html=False, include_plotlyjs=plotlyjs))
        plotlyjs = False
    if plotlyjs:  # nothing plotted yet but still load the library so the page is valid
        figures_html.append(f'<script src="https://cdn.plot.ly/plotly-2.min.js"></script>'
                            if not offline else '')

    panels = ''.join(f'<div class="panel">{fh}</div>' for fh in figures_html if fh)

    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>ProPol report - {_esc(basename)}</title>
<style>{_CSS}</style></head>
<body><div class="wrap">
<h1>ProPol report &mdash; {_esc(basename)}</h1>
{_summary_header(run_info, num_foreign)}
{panels}
<h2>Foreign insertions</h2>
{_foreign_table(ins_rows)}
<h2>Organism conflicts</h2>
{_conflicts_table(conflict_rows)}
</div></body></html>
"""
    with open(output_path, 'w') as fo:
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
