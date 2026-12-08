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


def cmd_sheet(args):
    from .samplesheet import SheetError, read_sheet
    try:
        rows = read_sheet(args.file)
    except SheetError as e:
        sys.exit(str(e))
    groups = {}
    for r in rows:
        groups.setdefault(r["group"], []).append(r["sample"])
    print(f"{len(rows)} samples in {len(groups)} group{'s' if len(groups) > 1 else ''}: OK")
    for g, ss in groups.items():
        ctl = next(r["control"] for r in rows if r["group"] == g)
        print(f"  {g}{' (control)' if ctl else ''}: {', '.join(ss)}")
    for r in rows:
        extra = [f"calls: {', '.join(pathlib.Path(c).name for c in r['calls'])}"] if r["calls"] else []
        extra += [f"{k}={v}" for k, v in r["meta"].items()]
        print(f"  {r['sample']}: {r['bam']}" + (f"  [{'; '.join(extra)}]" if extra else ""))


def cmd_calls(args):
    from .report import parse_call_rows
    try:
        rows = parse_call_rows(args.file)
    except (ValueError, OSError) as e:
        sys.exit(str(e))
    for r in rows:
        cols = [f"{r['a']}::{r['b']}", str(r["reads"]), r["caller"]] + ([r["sample"]] if r["sample"] else [])
        print("\t".join(cols))


def main(argv=None):
    ap = argparse.ArgumentParser(prog="junctura", description="Junctura Viewer: gene fusions, explained.")
    ap.add_argument("--version", action="version", version=f"junctura {__version__}")
    sub = ap.add_subparsers(dest="cmd", metavar="command")
    sub.required = True

    from .report import add_arguments
    p = sub.add_parser("sheet", help="check a sample sheet",
                       description="Check a sample sheet and list its samples, groups, files and metadata.")
    p.add_argument("file")
    p.set_defaults(func=cmd_sheet)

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
                       description="List the calls in CTAT-LR-Fusion, STAR-Fusion, JAFFA/JAFFAL or Arriba output: fusion, reads, caller and sample.")
    p.add_argument("file")
    p.set_defaults(func=cmd_calls)

    args = ap.parse_args(argv)
    try:
        args.func(args)
    except FileNotFoundError as e:
        sys.exit(f"junctura: {e.filename or e}: file not found")
    except PermissionError as e:
        sys.exit(f"junctura: {e.filename or e}: permission denied")
    except KeyboardInterrupt:
        sys.exit(130)


if __name__ == "__main__":
    main()
