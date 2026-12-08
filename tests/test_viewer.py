"""The viewer in a real browser: the demo, and a report built from the synthetic
data. Skipped when Playwright or its Chromium is not installed:
    pip install playwright && playwright install chromium
"""
import pathlib

import pytest

from conftest import NORMAL, TUMOUR, run_report

sync_api = pytest.importorskip("playwright.sync_api")
APP = pathlib.Path(__file__).resolve().parents[1] / "app" / "index.html"
VIEWS = ("genome", "map", "reads", "protein")


@pytest.fixture(scope="module")
def page():
    with sync_api.sync_playwright() as p:
        try:
            b = p.chromium.launch()
        except Exception as e:  # no browser downloaded
            pytest.skip(f"Chromium not available: {e}")
        pg = b.new_page(viewport={"width": 1400, "height": 1000})
        pg.errors = []
        pg.on("pageerror", lambda e: pg.errors.append(str(e)))
        yield pg
        b.close()


def walk(pg):
    for v in VIEWS:
        pg.click(f'.tabs [data-v="{v}"]')
    for m in ("metro", "sashimi"):
        pg.click('.tabs [data-v="map"]')
        pg.click(f'#mst [data-m="{m}"]')
    pg.click('#mst [data-m="metro"]')
    for s in ("even", "scale"):
        pg.click(f'#msc [data-s="{s}"]')
    for z in ("in", "in", "out", "fit"):
        pg.click(f'#zm [data-z="{z}"]')
    pg.click('.tabs [data-v="reads"]')
    for x in ("tx", "gen", "genc"):
        pg.click(f'#rax [data-x="{x}"]')
    for c in ("metro", "sashimi", "reads"):
        pg.click(f'#cmpV [data-c="{c}"]')


def test_demo(page):
    page.goto(APP.as_uri())
    assert "EML4::ALK" in page.inner_text("#title")
    walk(page)
    page.select_option("#selS", "T2")  # the sample with the novel KIF5B fusion
    page.select_option("#selF", "KIF5B::6q22")
    walk(page)
    assert page.errors == []


def test_caller_files_load(page):
    page.goto(APP.as_uri())
    for f in sorted((APP.parents[1] / "examples").glob("*.[tc]sv")):
        page.set_input_files("#file", str(f))
        assert "calls" in page.inner_text("#srcl"), f.name
    assert page.errors == []


def test_report(page, synth):
    r = run_report(synth, "--html", str(synth / "view.html"), out="view.json")
    assert r.returncode == 0, r.stderr
    page.goto((synth / "view.html").as_uri())
    assert "GA::GB" in page.inner_text("#title")
    opts = page.eval_on_selector_all("#selS option", "o=>o.map(x=>x.textContent)")
    assert any(TUMOUR in o for o in opts) and any(NORMAL in o for o in opts)
    assert "P7" in page.inner_text("#sum")
    rows = page.eval_on_selector_all("#calls tbody tr", "rs=>rs.map(r=>r.className)")
    assert rows.count("dis") == 1  # GX::GY: called, but no reads
    walk(page)
    page.click('#refm [data-r="collapsed"]')
    walk(page)
    assert page.errors == []
