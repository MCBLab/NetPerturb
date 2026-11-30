"""Screenshot each top-level section of a NetPerturb HTML report.

Usage (inside the Playwright container):
    python report_screenshots.py <report.html> <out_dir> [width] [knockout]

knockout, e.g. "KIT · GMP-like", picks that target x identity in the
Knockout networks menu before the shot (the default entry may be trivial).

Writes <out_dir>/<NN>_<section-id>.png, one per level-2 section, plus
<out_dir>/00_full.png with the whole page.
"""
import sys
from pathlib import Path
from playwright.sync_api import sync_playwright

report, out_dir = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
width = int(sys.argv[3]) if len(sys.argv) > 3 else 1400
knockout = sys.argv[4] if len(sys.argv) > 4 else None
out_dir.mkdir(parents=True, exist_ok=True)

with sync_playwright() as p:
    browser = p.chromium.launch(args=["--no-sandbox"])
    page = browser.new_page(viewport={"width": width, "height": 1000}, device_scale_factor=2)
    page.goto(report.as_uri(), wait_until="networkidle", timeout=180_000)
    page.wait_for_timeout(3000)  # let htmlwidgets (DT, plotly) finish drawing
    if knockout:
        # the menu is a plotly updatemenu with hundreds of entries; apply the
        # matching button's update through the plotly API instead of clicking
        found = page.evaluate(r"""(label) => {
            const gd = document.querySelector('#knockout-networks .js-plotly-plot');
            if (!gd) return 'no plot';
            const menus = gd.layout.updatemenus || [];
            for (let m = 0; m < menus.length; m++) {
                const bs = menus[m].buttons || [];
                const norm = t => (t || '').replace(/\s+/g, ' ').trim();
                const i = bs.findIndex(b => norm(b.label) === norm(label));
                if (i < 0) continue;
                const b = bs[i];
                Plotly[b.method || 'update'](gd, ...(b.args || []));
                Plotly.relayout(gd, {[`updatemenus[${m}].active`]: i});
                return 'ok';
            }
            return 'labels: ' + menus.flatMap(mm => (mm.buttons || []).map(b => b.label)).slice(0, 15).join(' | ');
        }""", knockout)
        print("knockout menu:", found)
        page.wait_for_timeout(1500)
    page.screenshot(path=str(out_dir / "00_full.png"), full_page=True)
    secs = page.locator("section.level2")
    for i in range(secs.count()):
        s = secs.nth(i)
        sid = s.get_attribute("id") or f"section{i + 1}"
        s.scroll_into_view_if_needed()
        page.wait_for_timeout(500)
        s.screenshot(path=str(out_dir / f"{i + 1:02d}_{sid}.png"))
        print(f"{i + 1:02d}_{sid}", s.bounding_box()["height"])
    browser.close()
