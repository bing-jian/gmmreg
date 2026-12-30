#!/usr/bin/env python3
"""Exports the diagrams of docs/diagrams/algorithms.html as standalone SVGs.

Most diagrams are drawn by the page's script, so the page is rendered in
headless Chrome first (--dump-dom). Each <svg id=...> is then written to
docs/images/algo_<name>.svg, made to stand alone for an <img> tag:

  - an xmlns attribute;
  - its own navy background, so it reads the same in light and dark themes;
  - currentColor (the page's text colour) replaced by that colour;
  - fonts fall back to the system sans-serif (an <img> cannot load web fonts).

Usage: python3 docs/diagrams/export_svgs.py [--chrome PATH]
"""

import argparse
import pathlib
import re
import shutil
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
PAGE = HERE / 'algorithms.html'
OUT = HERE.parent / 'images'

BACKGROUND = '#0b1433'
INK = '#eef1ff'

# SVG id in the page -> file name under docs/images/.
NAMES = {
    'hero': 'algo_fish.svg',
    'pipeline': 'algo_pipeline.svg',
    'overlap': 'algo_overlap.svg',
    'warps': 'algo_transforms.svg',
    'scales': 'algo_multiscale.svg',
    'em': 'algo_em.svg',
    'engines-fig': 'algo_gauss_transforms.svg',
    'engine-choice': 'algo_engine_choice.svg',
}


def find_chrome(explicit):
    if explicit:
        return explicit
    for name in ('google-chrome', 'chromium', 'chromium-browser', 'chrome'):
        path = shutil.which(name)
        if path:
            return path
    sys.exit('No Chrome or Chromium found; pass --chrome PATH.')


def render(chrome):
    cmd = [chrome, '--headless=new', '--disable-gpu', '--no-sandbox',
           '--virtual-time-budget=5000', '--dump-dom', PAGE.as_uri()]
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout


def standalone(svg):
    m = re.match(r'<svg\b([^>]*)>', svg)
    attrs = re.sub(r'\s(id|class|role)="[^"]*"', '', m.group(1))
    view_box = re.search(r'viewBox="([^"]+)"', attrs).group(1).split()
    width, height = view_box[2], view_box[3]
    if 'xmlns=' not in attrs:
        attrs = ' xmlns="http://www.w3.org/2000/svg"' + attrs
    body = svg[m.end():]
    body = body.replace('currentColor', INK)
    body = body.replace('Red Hat Text, sans-serif', 'Helvetica, Arial, sans-serif')
    return (f'<svg{attrs} width="{width}" height="{height}" '
            f'font-family="Helvetica, Arial, sans-serif" color="{INK}">'
            f'<rect width="100%" height="100%" fill="{BACKGROUND}"/>' + body + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--chrome', help='path to Chrome or Chromium')
    args = parser.parse_args()

    dom = render(find_chrome(args.chrome))
    OUT.mkdir(exist_ok=True)
    for svg_id, name in NAMES.items():
        m = re.search(r'<svg id="%s".*?</svg>' % re.escape(svg_id), dom, re.S)
        if not m:
            sys.exit(f'SVG #{svg_id} not found in the rendered page.')
        (OUT / name).write_text(standalone(m.group(0)), encoding='utf-8')
        print(f'wrote docs/images/{name}')


if __name__ == '__main__':
    main()
