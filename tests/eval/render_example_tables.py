#!/usr/bin/env python3
"""Regenerate the README's example tables from a real parse output.

Reads <output>/<basename>.ins.tsv and .query.tsv, renders selected columns as PNG, and
writes example_data/query.ins.png and query.query.png. Values come from the TSV files
only. Needs Pillow, which is not a dependency of Alienist:

    alienist parse --database swissprot.sql --input query.blast --output alienist_out \\
        --basename query --query example_data/query.fasta
    python tests/eval/render_example_tables.py alienist_out
"""

import argparse
import csv
import os

from PIL import Image, ImageDraw, ImageFont

DEFAULT_DEST = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'example_data')
FONT_SIZE = 26
PAD_X, PAD_Y = 18, 12
# macOS and common Linux locations; Pillow's built-in font is the fallback
FONTS = (('/System/Library/Fonts/Menlo.ttc', 0, 1),
         ('/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf', 0, 0))
INS_COLUMNS = ['ins_name', 'ins_site', 'ins_loci_name', 'ins_loci_coordinates', 'ins_organism',
               'foreign_call', 'identity_global', 'confidence', 'call']
QUERY_COLUMNS = ['query', 'family', 'genus', 'name', 'taxid', 'assignment_iteration',
                 'numBP_uniq', 'assignment_confidence']
QUERY_CONTIGS = ('NZ_JACVMB010000016.1', 'NZ_JACVMB010000018.1',
                 'NZ_JACVMB010000019.1', 'NZ_JACVMB010000021.1')


def load_fonts():
    for path, regular, bold in FONTS:
        if os.path.exists(path):
            return (ImageFont.truetype(path, FONT_SIZE, index=regular),
                    ImageFont.truetype(path, FONT_SIZE, index=bold))
    font = ImageFont.load_default()
    return font, font


def shorten(text, limit):
    return text if len(text) <= limit else text[:limit - 3] + '...'


def read_rows(path):
    with open(path) as fo:
        return list(csv.DictReader(fo, delimiter='\t'))


def render(path, columns, rows, highlighted, fonts):
    """Write one table; rows whose index is in `highlighted` get a shaded background."""
    font, bold = fonts
    table = [columns] + [[row[c] for c in columns] for row in rows]
    widths = [max(max(font.getlength(line[i]) for line in table[1:]),
                  bold.getlength(columns[i])) + 2 * PAD_X for i in range(len(columns))]
    row_height = FONT_SIZE + 2 * PAD_Y
    width, height = int(sum(widths)) + 2, row_height * len(table) + 2
    image = Image.new('RGB', (width, height), 'white')
    draw = ImageDraw.Draw(image)
    for r, line in enumerate(table):
        y = r * row_height
        if r == 0:
            background = '#e8eef2'
        elif r - 1 in highlighted:
            background = '#fff3cd'
        else:
            background = '#f7f8f9' if r % 2 == 0 else 'white'
        draw.rectangle([0, y, width, y + row_height], fill=background)
        x = 0
        for c, text in enumerate(line):
            draw.text((x + PAD_X, y + PAD_Y - 2), text, font=bold if r == 0 else font, fill='#1f2d36')
            x += widths[c]
        draw.line([0, y, width, y], fill='#c9d1d6')
    draw.line([0, height - 1, width, height - 1], fill='#c9d1d6')
    x = 0
    for column_width in widths[:-1]:
        x += column_width
        draw.line([x, 0, x, height], fill='#c9d1d6')
    draw.rectangle([0, 0, width - 1, height - 1], outline='#9aa7af')
    image.save(path, optimize=True)
    print(f'wrote {path} ({width}x{height})')


def main():
    parser = argparse.ArgumentParser(description="Regenerate the README's example tables.")
    parser.add_argument('output', help='The parse output directory')
    parser.add_argument('--basename', default='query', help='Basename of the outputs (default: query)')
    parser.add_argument('--dest', default=DEFAULT_DEST,
                        help='Directory for the PNG files (default: example_data)')
    args = parser.parse_args()
    fonts = load_fonts()

    insertions = read_rows(os.path.join(args.output, args.basename + '.ins.tsv'))
    for row in insertions:
        row['ins_organism'] = shorten(row['ins_organism'], 40)
    render(os.path.join(args.dest, 'query.ins.png'), INS_COLUMNS, insertions,
           {i for i, row in enumerate(insertions) if row['ins_name'] == 'AMPC_ECOLI'}, fonts)

    assignments = [row for row in read_rows(os.path.join(args.output, args.basename + '.query.tsv'))
                   if row['query'] in QUERY_CONTIGS]
    for row in assignments:
        row['name'] = shorten(row['name'], 44)
    render(os.path.join(args.dest, 'query.query.png'), QUERY_COLUMNS, assignments,
           {i for i, row in enumerate(assignments) if row['query'] == 'NZ_JACVMB010000019.1'}, fonts)


if __name__ == '__main__':
    main()
