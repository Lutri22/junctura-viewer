"""The sample sheet: which files belong to which sample.

A TSV or CSV file with a header row. Column names are not case-sensitive.

  sample             required  any name, unique; used as given in the report
  bam                required  indexed BAM or CRAM (.bai, .csi or .crai) with split
                               alignments; a local path or a URL (https, s3, ftp)
  group              optional  e.g. tumour, normal, treated; default: one group
  control            optional  yes/no: the group is a control group
  calls              optional  caller output for this sample; several files with ';'
  mapped_millions    optional  mapped reads of the whole BAM, in millions
  group_description  optional  shown under the group name

Every other column (patient, tissue, treatment, batch, ...) is kept as sample
metadata and shown in the viewer. Relative paths are relative to the sheet.
"""
import csv
import pathlib
import re

KNOWN = {"sample", "bam", "group", "control", "calls", "mapped_millions", "group_description"}
YES, NO = {"yes", "y", "true", "1"}, {"no", "n", "false", "0", ""}


class SheetError(Exception):
    pass


def is_url(p):
    return bool(re.match(r"^[a-z][a-z0-9+.-]*://", str(p), re.I))


def _resolve(base, p):
    if is_url(p):
        return p
    q = pathlib.Path(p).expanduser()
    return q if q.is_absolute() else (base / q)


def _index_of(bam):
    for c in (bam.with_name(bam.name + ".bai"), bam.with_suffix(".bai"), bam.with_name(bam.name + ".csi"), bam.with_name(bam.name + ".crai")):
        if c.exists():
            return c
    return None


def read_sheet(path, check_files=True):
    """Rows of the sheet as dicts: sample, bam, group, control, calls (list of
    paths), mapped_millions (float or None), group_description, meta (dict).
    Raises SheetError listing every problem found."""
    path = pathlib.Path(path)
    if not path.exists():
        raise SheetError(f"{path}: no such file")
    text = path.read_text(encoding="utf-8-sig")
    lines = [l for l in text.splitlines() if l.strip() and not l.lstrip().startswith("#")]
    if not lines:
        raise SheetError(f"{path}: empty")
    delim = "\t" if "\t" in lines[0] else ","
    rd = csv.reader(lines, delimiter=delim)
    head = [h.strip() for h in next(rd)]
    low = [h.lower() for h in head]
    errs = []
    for need in ("sample", "bam"):
        if need not in low:
            errs.append(f"{path}: needs a '{need}' column (found: {', '.join(head)})")
    if errs:
        raise SheetError("\n".join(errs))
    dup = {h for h in low if low.count(h) > 1}
    if dup:
        raise SheetError(f"{path}: repeated columns: {', '.join(sorted(dup))}")
    base = path.parent
    rows, seen, gctl = [], {}, {}
    for n, r in enumerate(rd, start=2):
        if len(r) != len(head):
            errs.append(f"line {n}: {len(r)} fields, the header has {len(head)}")
            continue
        d = {k: v.strip() for k, v in zip(low, r)}
        meta = {h: v.strip() for h, v in zip(head, r) if h.lower() not in KNOWN and v.strip()}
        s = d["sample"]
        if not s:
            errs.append(f"line {n}: empty sample name")
            continue
        if s in seen:
            errs.append(f"line {n}: sample '{s}' is also on line {seen[s]}")
        seen[s] = n
        bam = _resolve(base, d["bam"]) if d["bam"] else None
        if not bam:
            errs.append(f"line {n} ({s}): no bam")
        elif check_files and not is_url(bam):
            if not bam.exists():
                errs.append(f"line {n} ({s}): {bam} not found")
            elif not _index_of(bam):
                errs.append(f"line {n} ({s}): {bam.name} has no index; run: samtools index {bam}")
            elif bam.suffix.lower() not in (".bam", ".cram"):
                errs.append(f"line {n} ({s}): {bam.name} is not a .bam or .cram file")
        ctl = d.get("control", "").lower()
        if ctl not in YES | NO:
            errs.append(f"line {n} ({s}): control must be yes or no, not '{d.get('control')}'")
        grp = d.get("group") or "all samples"
        c = ctl in YES
        if grp in gctl and gctl[grp][0] != c:
            errs.append(f"line {n} ({s}): group '{grp}' is marked control on line {gctl[grp][1]} but not here, or the reverse")
        gctl.setdefault(grp, (c, n))
        mm = d.get("mapped_millions", "")
        try:
            mm = float(mm) if mm else None
            if mm is not None and mm <= 0:
                raise ValueError
        except ValueError:
            errs.append(f"line {n} ({s}): mapped_millions must be a positive number, not '{d.get('mapped_millions')}'")
            mm = None
        calls = [_resolve(base, x.strip()) for x in d.get("calls", "").split(";") if x.strip()]
        if check_files:
            for cf in calls:
                if not cf.exists():
                    errs.append(f"line {n} ({s}): calls file {cf} not found")
        rows.append({"sample": s, "bam": str(bam) if bam else "", "group": grp, "control": c, "calls": [str(x) for x in calls],
                     "mapped_millions": mm, "group_description": d.get("group_description", ""), "meta": meta, "line": n})
    if not rows and not errs:
        errs.append(f"{path}: no samples")
    if errs:
        raise SheetError(f"{path}:\n  " + "\n  ".join(errs))
    return rows
