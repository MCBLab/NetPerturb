"""Bind the section screenshots of report_screenshots.py into one PDF,
one page per report section, each page sized to its screenshot.

Usage (inside the Playwright container):
    python report_additional_file.py <shots_dir> <out.pdf> "<title>" "<note>"
"""
import base64
import struct
import sys
from pathlib import Path
from playwright.sync_api import sync_playwright

shots, out = Path(sys.argv[1]), Path(sys.argv[2]).resolve()
title = sys.argv[3] if len(sys.argv) > 3 else "NetPerturb report"
note = sys.argv[4] if len(sys.argv) > 4 else ""
SCALE = 2  # device_scale_factor used for the screenshots


def png_size(p):
    with open(p, "rb") as f:
        head = f.read(24)
    return struct.unpack(">II", head[16:24])


from io import BytesIO
from pypdf import PdfReader, PdfWriter

CSS = """body { margin: 0; font-family: Lato, "Helvetica Neue", Arial, sans-serif; color: #1f1e1c; }
h1 { font-size: 26px; margin: 0 0 6px; } p { font-size: 14px; color: #52514e; margin: 0 0 24px; }
img { display: block; }"""

files = [p for p in sorted(shots.glob("[0-9][0-9]_*.png")) if not p.name.startswith("00_")]
writer = PdfWriter()
with sync_playwright() as pw:
    b = pw.chromium.launch(args=["--no-sandbox"])
    pg = b.new_page()
    for i, p in enumerate(files):
        w, h = (v / SCALE for v in png_size(p))
        head = f"<h1>{title}</h1><p>{note}</p>" if i == 0 else ""
        b64 = base64.b64encode(p.read_bytes()).decode()
        pg.set_viewport_size({"width": int(w) + 80, "height": 800})
        pg.set_content(f'<!doctype html><html><head><meta charset="utf-8"><style>{CSS}</style></head><body>'
                       f'<div id="c" style="padding:40px;width:{w:.0f}px">{head}'
                       f'<img src="data:image/png;base64,{b64}" width="{w:.0f}"></div></body></html>', wait_until="load")
        hh = pg.locator("#c").bounding_box()["height"]
        pdf = pg.pdf(width=f"{w + 80:.0f}px", height=f"{hh + 2:.0f}px", print_background=True,
                     margin={"top": "0", "bottom": "0", "left": "0", "right": "0"})
        for page in PdfReader(BytesIO(pdf)).pages:
            writer.add_page(page)
    b.close()
with open(out, "wb") as f:
    writer.write(f)
print(out, len(writer.pages), "pages from", len(files), "sections")
