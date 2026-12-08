"""Command line: junctura report | view | calls."""
import argparse
import json
import pathlib
import sys

from . import __version__


def cmd_report(args):
    from . import report
    report.run(args)


def cmd_view(args):
    from .viewer import embed
    txt = None
    if args.report:
        src = pathlib.Path(args.report)
        txt = src.read_text(encoding="utf-8")
        try:
            d = json.loads(txt)
        except ValueError:
            sys.exit(f"{src}: not a JSON report")
        if d.get("junctura") != 1:
            sys.exit(f"{src}: not a Junctura report")
        out = pathlib.Path(args.out or src.with_suffix(".html"))
    else:
        out = pathlib.Path(args.out or "junctura-viewer.html")
    out.write_text(embed(txt), encoding="utf-8")
    print(f"wrote {out}", file=sys.stderr)
    if args.open:
        import webbrowser
        if not webbrowser.open(out.resolve().as_uri()):
            print(f"could not open a browser; open {out.resolve()} yourself", file=sys.stderr)


def cmd_calls(args):
    from .report import parse_calls
    for a, b in parse_calls(args.file):
        print(f"{a}::{b}")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="junctura", description="Junctura Viewer: gene fusions, explained.")
    ap.add_argument("--version", action="version", version=f"junctura {__version__}")
    sub = ap.add_subparsers(dest="cmd", metavar="command")
    sub.required = True

    from .report import add_arguments
    p = sub.add_parser("report", help="build a report from BAM files and a GTF",
                       description="Build a report from indexed BAM files with split alignments, a GTF, and the fusions to look at.")
    add_arguments(p)
    p.set_defaults(func=cmd_report)

    p = sub.add_parser("view", help="write the viewer as one HTML file, with a report built in",
                       description="Write the viewer as a single HTML file. With a report, the report is built in; without one, the viewer opens on its demo.")
    p.add_argument("report", nargs="?", help="report JSON from 'junctura report'")
    p.add_argument("-o", "--out", help="HTML file to write (default: next to the report, or junctura-viewer.html)")
    p.add_argument("--open", action="store_true", help="open it in the default browser")
    p.set_defaults(func=cmd_view)

    p = sub.add_parser("calls", help="list the fusions in caller output",
                       description="List the gene pairs in CTAT-LR-Fusion, STAR-Fusion, JAFFA/JAFFAL or Arriba output.")
    p.add_argument("file")
    p.set_defaults(func=cmd_calls)

    args = ap.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
