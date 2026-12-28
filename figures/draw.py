"""Rebuild the repository illustrations with Python and resvg-py."""
from pathlib import Path
import math
import resvg_py

ROOT = Path(__file__).resolve().parents[1]
svg = []
add = svg.append


def start(w, h):
    """Start an editable SVG drawing."""
    svg.clear()
    add(f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">')


def save(name, size):
    """Write the master and a browser-friendly raster."""
    source = '\n'.join(svg + ['</svg>'])
    (ROOT / (name + '.svg')).write_text(source, encoding='utf8')
    (ROOT / (name + '.png')).write_bytes(resvg_py.svg_to_bytes(svg_string=source, width=size))


def path(d, c, w, extra=''):
    """Draw a connected path."""
    add(f'<path d="{d}" stroke="{c}" stroke-width="{w}" stroke-linecap="round" fill="none" {extra}/>')


def dot(x, y, r, c, outline='none', w=0):
    """Draw a graph vertex."""
    add(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}" stroke="{outline}" stroke-width="{w}"/>')


def rect(x, y, w, h, c, r=0):
    """Draw a block with optional corner rounding."""
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{c}"/>')


def logo():
    """Four twisted strands around a black square."""
    start(512, 512)
    rect(0, 0, 512, 512, '#000')
    hues = ['#2EDACC', '#29A9FF', '#FF784D', '#BA92FA']
    for strand in range(4):
        pts = []
        for n in range(19):
            u = n / 18
            a = math.pi * (1.5 + .5 * strand + .5 * u)
            radius = 145 + 49 * math.sin(2 * math.pi * u)
            x, y = 256 + radius * math.cos(a), 256 + radius * math.sin(a)
            pts.append((round(x, 2), round(y, 2)))
        def p(i):
            return '%g %g' % pts[i]
        for i in range(0, 13, 2):
            path(f'M{p(i)} L{p(i+6)}', hues[strand], 2.6, 'opacity=".6"')
        path('M' + ' L'.join(map(p, range(19))), hues[strand], 6)
        for i, (x, y) in enumerate(pts[:-1]):
            if i % 2 == 0:
                dot(x, y, 10 if i in (0, 4, 12) else 6, hues[strand], '#000', 2)
        a = strand * 90
        add(f'<g transform="rotate({a} 256 256)">')
        path('M256 111 L317 62 L379 87 L419 148 L377 199 L346 224', hues[strand], 3.8)
        path('M317 62 L377 199 M379 87 L346 224 M419 148 L456 177', hues[strand], 2.5)
        for x, y, r in [(317, 62, 7), (379, 87, 11), (419, 148, 8), (377, 199, 6), (456, 177, 5)]:
            dot(x, y, r, hues[strand], '#000', 2)
        add('</g>')
    add('<g transform="rotate(-12 256 256)">')
    rect(189, 189, 134, 134, '#f4f4ef')
    rect(201, 201, 110, 110, '#000')
    add('</g>')
    save('metaMalevich', 1024)


ink, muted, teal, purple, orange, blue, pale = '#172D3E', '#47647B', '#008574', '#895DA9', '#C36522', '#0081B5', '#D9E5EB'


def label(x, y, s, size=20, c=ink, bold=True):
    """Set a centered label."""
    weight = 700 if bold else 400
    add(f'<text font-family="Arial, sans-serif" font-weight="{weight}" font-size="{size}" fill="{c}" text-anchor="middle" x="{x}" y="{y}">{s}</text>')


def arrow(x, y, end, c=muted):
    """Draw a right-pointing arrow."""
    path(f'M{x} {y} H{end-8}', c, 3)
    add(f'<path d="M{end-10} {y-6} l12 6 -12 6 Z" fill="{c}"/>')


def workflow():
    """Diagram of classifier pooling and one optional neighbourhood vote."""
    start(1080, 478)
    rect(0, 0, 1080, 478, '#C7DAE3', 14)
    rect(2, 2, 1076, 474, 'white', 12)
    add('<path d="M2 231 H1078 V464 Q1078 476 1066 476 H14 Q2 476 2 464Z" fill="#ECF8F6"/>')
    for x, title in [(155, 'MetaMetro layers'), (540, 'Pooled evidence'), (924, 'Taxon profile')]:
        label(x, 43, title, 24, blue if x > 800 else ink)
    for i, name in enumerate(['Kraken 2', 'Kaiju', 'Metax']):
        x = 68 + i * 87
        label(x, 78, name, 16)
        for j, c in enumerate([[teal, purple, pale, teal], [teal, pale, pale, teal], [purple, purple, pale, orange]][i]):
            rect(x-30, 94+25*j, 60, 16, c, 5)
    label(155, 214, 'One row per unitig', 18, muted, False)
    arrow(300, 137, 431)
    label(365, 116, 'Average', 18)
    for i, (left, right, w) in enumerate([(teal, purple, 100), (purple, purple, 150), (pale, pale, 150), (teal, orange, 100)]):
        rect(465, 92+25*i, 150, 18, right, 4)
        rect(465, 92+25*i, w, 18, left, 4)
    label(540, 214, 'Empty layers abstain', 18, muted, False)
    arrow(648, 137, 793)
    label(721, 96, 'Weight by', 18)
    label(721, 117, 'unitig length', 18)
    for n, (c, l) in enumerate([(teal, 183), (purple, 135), (orange, 58), (pale, 38)]):
        rect(834, 82+n*28, l, 18, c, 4)
    label(924, 214, 'Share of assembled bases', 18, muted, False)
    label(540, 274, 'Optional hybrid vote', 24, teal)
    path('M916 350 V317 Q916 306 905 306 H787 Q776 306 776 295 V149', teal, 2.8)
    add('<path d="M770 151 L776 139 L782 151Z" fill="#008574"/>')
    path('M916 350 V362', teal, 2.8)
    for x, y, r, c in [(92, 322, 14, teal), (89, 396, 12, teal), (221, 316, 12, purple), (219, 401, 15, teal)]:
        path(f'M{x} {y} L156 360', muted, 2.7)
        dot(x, y, r, c)
    dot(156, 360, 18, 'white', muted, 2)
    label(156, 367, '?', 20)
    label(155, 451, '4-mer neighbours', 19)
    arrow(277, 362, 402, teal)
    label(340, 339, 'Vote', 18, teal)
    for x, c in [(479, teal), (520, teal), (561, teal), (602, purple)]:
        path(f'M{x} 331 L{503 if c==teal else 602} 388', c, 2.6)
        dot(x, 331, 10, c)
    dot(503, 388, 17, teal)
    dot(602, 388, 11, purple)
    label(540, 451, 'Genus, then taxid', 19)
    arrow(664, 362, 802, teal)
    label(733, 341, 'Update', 18, teal)
    rect(842, 361, 150, 19, teal, 5)
    label(916, 451, 'Low support only', 19)
    save('figures/workflow', 2160)


if __name__ == '__main__':
    logo()
    workflow()
