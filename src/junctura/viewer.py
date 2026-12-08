"""The bundled single-file viewer, and embedding reports into it."""
import pathlib

MARK = "<script>\n{"


def viewer_html():
    """Text of the viewer: the copy inside the installed package, or app/index.html
    when running from a source checkout."""
    try:
        from importlib.resources import files
        p = files("junctura").joinpath("viewer/index.html")
        if p.is_file():
            return p.read_text(encoding="utf-8")
    except (ImportError, FileNotFoundError, ModuleNotFoundError):
        pass
    dev = pathlib.Path(__file__).resolve().parents[2] / "app" / "index.html"
    if dev.is_file():
        return dev.read_text(encoding="utf-8")
    raise FileNotFoundError("viewer not found: reinstall junctura-viewer")


def embed(report_json=None, html=None):
    """The viewer with a report (JSON text) built in; the plain viewer if None."""
    html = html if html is not None else viewer_html()
    if report_json is None:
        return html
    if MARK not in html:
        raise ValueError("viewer file not recognised")
    tag = '<script type="application/json" id="jdata">' + report_json.replace("</", "<\\/") + "</script>\n"
    return html.replace(MARK, tag + MARK, 1)
