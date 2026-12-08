"""Smoke tests for the installed package: the bundled viewer, embedding and caller parsing."""
import json
import pathlib
import subprocess
import sys

import junctura
from junctura.report import parse_calls
from junctura.viewer import embed, viewer_html

EXAMPLES = pathlib.Path(__file__).resolve().parents[1] / "examples"


def test_version():
    out = subprocess.run([sys.executable, "-m", "junctura", "--version"], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == f"junctura {junctura.__version__}"


def test_viewer_is_bundled():
    html = viewer_html()
    assert html.startswith("<!DOCTYPE html>")
    assert "Junctura Viewer" in html


def test_embed_escapes_script_end():
    rep = json.dumps({"junctura": 1, "title": "</script><b>x</b>"})
    html = embed(rep)
    i = html.index('id="jdata">')
    block = html[i:html.index("</script>", i)]
    assert "</script><b>" not in block
    assert "<\\/script>" in block


def test_parse_examples():
    pairs = {f.name: parse_calls(f) for f in EXAMPLES.iterdir() if f.suffix in (".tsv", ".csv")}
    assert pairs, "no example files"
    for name, p in pairs.items():
        assert p, name
        assert all(a and b for a, b in p), name


def test_view_command(tmp_path):
    rep = tmp_path / "r.json"
    rep.write_text(json.dumps({"junctura": 1, "models": {}, "samples": []}))
    subprocess.run([sys.executable, "-m", "junctura", "view", str(rep)], check=True, capture_output=True)
    assert 'id="jdata"' in (tmp_path / "r.html").read_text()
