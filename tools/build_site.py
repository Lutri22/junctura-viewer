"""Assemble the GitHub Pages site: the viewer with its simulated demo.

    python tools/build_site.py [OUT]        (default: _site)

The page is app/index.html with tags for search engines and link previews and a
link back to the repository. Files in site/ (for example a search engine
verification file) are copied as they are. Used by .github/workflows/pages.yml.
"""
import pathlib
import shutil
import sys

URL = "https://lutri22.github.io/junctura-viewer/"
REPO = "https://github.com/Lutri22/junctura-viewer"
TITLE = "Junctura Viewer · gene fusions"
DESC = ("Interactive viewer for gene fusion transcripts from long-read RNA sequencing: "
        "isoforms, reads, protein impact and sample comparison. Try the simulated demo in your browser; nothing is uploaded.")

ROOT = pathlib.Path(__file__).resolve().parents[1]


def page():
    html = (ROOT / "app" / "index.html").read_text(encoding="utf-8")
    head = (f'<meta name="description" content="{DESC}">\n'
            f'<link rel="canonical" href="{URL}">\n'
            '<meta property="og:type" content="website">\n'
            f'<meta property="og:title" content="{TITLE}">\n'
            f'<meta property="og:description" content="{DESC}">\n'
            f'<meta property="og:url" content="{URL}">\n'
            f'<meta property="og:image" content="{URL}social-preview.png">\n'
            '<meta name="twitter:card" content="summary_large_image">\n')
    foot = (f'<p style="max-width:760px;margin:4px auto 28px;padding:0 16px;font-size:13px;text-align:center">'
            'This page runs in your browser: files you open here are read on your computer and never uploaded. '
            'It opens caller output and reports from the <code>junctura</code> command. For reads, isoforms and '
            'protein from your BAM files, install the command (<code>pip install junctura-viewer</code>). '
            f'To work offline, download <a href="{REPO}/releases/latest">junctura-viewer.html</a>. '
            f'<a href="{REPO}">Source and documentation on GitHub</a> · MIT licence.</p>\n')
    for mark in ("</title>\n", "</footer>\n"):
        if html.count(mark) != 1:
            sys.exit(f"app/index.html: expected one {mark.strip()}")
    html = html.replace("</title>\n", "</title>\n" + head, 1).replace("</footer>\n", "</footer>\n" + foot, 1)
    return html


def main(out="_site"):
    out = pathlib.Path(out)
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    (out / "index.html").write_text(page(), encoding="utf-8")
    shutil.copy(ROOT / "assets" / "social-preview.png", out / "social-preview.png")
    (out / "robots.txt").write_text(f"User-agent: *\nAllow: /\nSitemap: {URL}sitemap.xml\n", encoding="utf-8")
    (out / "sitemap.xml").write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
        f"  <url><loc>{URL}</loc></url>\n</urlset>\n", encoding="utf-8")
    extra = ROOT / "site"
    if extra.is_dir():
        shutil.copytree(extra, out, dirs_exist_ok=True)
    for f in sorted(out.rglob("*")):
        if f.is_file():
            print(f"{f.relative_to(out)}  {f.stat().st_size:,} bytes")


if __name__ == "__main__":
    main(*sys.argv[1:])
