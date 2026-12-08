#!/usr/bin/env python3
"""junctura-report: build a Junctura Viewer dataset from aligned reads.

Reads a gene annotation (GTF), one or more coordinate-sorted and indexed BAM
files with split alignments (SA tags, as written by minimap2), and the fusions
to look at. Writes a JSON dataset with the real reads, exon structures, reading
frame and protein for each fusion isoform, and optionally a copy of the viewer
with the dataset embedded.

  python tools/junctura_report.py --gtf genes.gtf --samples samples.tsv \
      --fusion BCR::ABL1 --html report.html

samples.tsv has a header and the columns: sample, group, bam, and optionally
mapped_millions (reads mapped in the whole BAM; used for reads per million) and
control (yes/no, marks control groups).

Only the regions of the fusion partners are read, so sliced BAMs work.
MIT licence. Part of Junctura Viewer.
"""
import argparse, collections, csv, gzip, hashlib, json, pathlib, re, sys, time, urllib.request

try:
    import pysam
except ImportError:
    sys.exit("junctura-report needs pysam: micromamba install -c bioconda pysam")

VERSION = "0.1.0"
CODE = {a + b + c: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[16 * i + 4 * j + k]
        for i, a in enumerate("TCAG") for j, b in enumerate("TCAG") for k, c in enumerate("TCAG")}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def log(*a):
    print(*a, file=sys.stderr)


def translate(s):
    out = []
    for i in range(0, len(s) - 2, 3):
        aa = CODE.get(s[i:i + 3].upper(), "X")
        if aa == "*":
            return "".join(out), True
        out.append(aa)
    return "".join(out), False


# ---------------------------------------------------------------- annotation
class Tx:
    def __init__(self, tid):
        self.id, self.exons, self.cds, self.tags, self.biotype, self.protein, self.name = tid, [], [], set(), "", "", ""


class Gene:
    def __init__(self, name):
        self.name, self.id, self.chr, self.strand, self.start, self.end, self.tx = name, "", "", "+", 0, 0, {}

    def order(self, iv):
        """Sort intervals 5'->3' in the direction of transcription."""
        return sorted(iv, key=lambda x: x[0], reverse=self.strand == "-")


def read_gtf(path, names):
    genes = {}
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] not in ("gene", "transcript", "exon", "CDS"):
                continue
            at = re.findall(r'(\S+) "([^"]*)"', p[8])
            d = {}
            tags = set()
            for k, v in at:
                if k == "tag":
                    tags.add(v)
                else:
                    d.setdefault(k, v)
            nm = d.get("gene_name") or d.get("gene_id")
            if nm not in names:
                continue
            g = genes.setdefault(nm, Gene(nm))
            s, e = int(p[3]), int(p[4])
            if p[2] == "gene":
                g.id, g.chr, g.strand, g.start, g.end = d.get("gene_id", ""), p[0], p[6], s, e
                continue
            t = g.tx.setdefault(d["transcript_id"], Tx(d["transcript_id"]))
            t.tags |= tags
            t.biotype = d.get("transcript_biotype") or d.get("transcript_type") or t.biotype
            t.name = d.get("transcript_name", t.name)
            if not g.chr:
                g.chr, g.strand = p[0], p[6]
            if p[2] == "exon":
                t.exons.append((s, e))
            elif p[2] == "CDS":
                t.cds.append((s, e))
                t.protein = d.get("protein_id", t.protein)
    for g in genes.values():
        if not g.start:
            g.start = min(s for t in g.tx.values() for s, _ in t.exons)
            g.end = max(e for t in g.tx.values() for _, e in t.exons)
        for t in g.tx.values():
            t.exons = g.order(t.exons)
    missing = [n for n in names if n not in genes]
    if missing:
        sys.exit(f"not in the GTF: {', '.join(missing)}")
    return genes


def canonical(g):
    def score(t):
        cl = sum(e - s + 1 for s, e in t.cds)
        return ("MANE_Select" in t.tags, "Ensembl_canonical" in t.tags, cl, sum(e - s + 1 for s, e in t.exons))
    return max(g.tx.values(), key=score)


def flatten(g, biotypes, cuts):
    """Collapsed model: every exon of the chosen transcripts, split at each exon
    boundary and at each fusion junction, so all isoforms share one axis."""
    txs = [t for t in g.tx.values() if "all" in biotypes or t.biotype in biotypes] or list(g.tx.values())
    iv = sorted({x for t in txs for x in t.exons})
    union = []
    for s, e in iv:
        if union and s <= union[-1][1] + 1:
            union[-1][1] = max(union[-1][1], e)
        else:
            union.append([s, e])
    bp = set()  # a bin starts at each of these positions
    for s, e in iv:
        bp.add(s)
        bp.add(e + 1)
    bp |= set(cuts)
    bins = []
    for s, e in union:
        pts = sorted(x for x in bp if s < x <= e)
        a = s
        for x in pts:
            bins.append((a, x - 1))
            a = x
        bins.append((a, e))
    return g.order(bins), len(txs)


# ---------------------------------------------------------------- alignments
def parse_aln(a):
    """Reference blocks (1-based, inclusive) split at introns, plus indel and
    mismatch positions."""
    pos, blocks, cur, ev = a.reference_start, [], None, []
    for op, n in a.cigartuples:
        if op in (0, 7, 8):
            if cur is None:
                cur = [pos + 1, pos]
            pos += n
            cur[1] = pos
        elif op == 2:
            if cur is None:
                cur = [pos + 1, pos]
            if n < 30:
                ev.append(pos + 1)
                pos += n
                cur[1] = pos
            else:  # long deletions are drawn as gaps
                blocks.append(cur)
                pos += n
                cur = None
        elif op == 3:
            if cur:
                blocks.append(cur)
            cur = None
            pos += n
        elif op == 1:
            ev.append(pos + 1)
    if cur:
        blocks.append(cur)
    if a.has_tag("MD"):
        try:
            ev += [r + 1 for q, r, b in a.get_aligned_pairs(matches_only=True, with_seq=True) if b and b.islower()]
        except Exception:
            pass
    return blocks, ev


def qspan(a):
    ct = a.cigartuples
    L = sum(n for op, n in ct if op in (0, 1, 4, 5, 7, 8))
    lead = ct[0][1] if ct[0][0] in (4, 5) else 0
    s = lead
    e = lead + sum(n for op, n in ct if op in (0, 1, 7, 8))
    return (L - e, L - s) if a.is_reverse else (s, e)


def identity(a):
    m = sum(n for op, n in a.cigartuples if op in (0, 1, 2, 7, 8))
    if a.has_tag("NM") and m:
        return 100 * (1 - a.get_tag("NM") / m)
    if a.has_tag("de"):
        return 100 * (1 - a.get_tag("de"))
    return None


def open_bam(path):
    return pysam.AlignmentFile(str(path), "rb")


def contig(bam, chrom):
    refs = set(bam.references)
    for c in (chrom, "chr" + chrom, chrom[3:] if chrom.startswith("chr") else None, "MT" if chrom == "chrM" else None):
        if c and c in refs:
            return c
    return None


def fetch(bam, g, pad=0):
    c = contig(bam, g.chr)
    if not c:
        return []
    return [a for a in bam.fetch(c, max(0, g.start - 1 - pad), g.end + pad) if not a.is_unmapped and not a.is_secondary]


# ---------------------------------------------------------------- sequence and domains
class Seq:
    def __init__(self, fasta, rest, cache):
        self.fa = pysam.FastaFile(str(fasta)) if fasta else None
        self.rest, self.cache = rest, pathlib.Path(cache)
        self.cache.mkdir(parents=True, exist_ok=True)

    def _get(self, path, body=None):
        key = hashlib.sha1((path + json.dumps(body)).encode()).hexdigest()[:20]
        f = self.cache / (key + ".json")
        if f.exists():
            return json.loads(f.read_text())
        url = "https://rest.ensembl.org" + path
        data = json.dumps(body).encode() if body is not None else None
        req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json", "Accept": "application/json", "User-Agent": f"junctura-report/{VERSION}"})
        for i in range(4):
            try:
                with urllib.request.urlopen(req, timeout=60) as r:
                    out = json.loads(r.read())
                f.write_text(json.dumps(out))
                time.sleep(0.1)
                return out
            except Exception as e:
                err = e
                time.sleep(2 * (i + 1))
        raise RuntimeError(f"Ensembl REST failed for {path}: {err}")

    def regions(self, chrom, ivs):
        """Plus-strand sequence of each (start, end) interval."""
        if self.fa:
            c = chrom if chrom in self.fa.references else ("chr" + chrom if "chr" + chrom in self.fa.references else chrom.replace("chr", ""))
            return [self.fa.fetch(c, s - 1, e).upper() for s, e in ivs]
        if not self.rest:
            return None
        c = chrom.replace("chr", "")
        out = []
        for i in range(0, len(ivs), 40):
            part = ivs[i:i + 40]
            res = self._get("/sequence/region/human", {"regions": [f"{c}:{s}..{e}:1" for s, e in part], "coord_system_version": "GRCh38"})
            m = {r["query"]: r["seq"].upper() for r in res}
            out += [m[f"{c}:{s}..{e}:1"] for s, e in part]
        return out

    def domains(self, protein):
        if not self.rest or not protein:
            return []
        try:
            res = self._get(f"/overlap/translation/{protein.split('.')[0]}?feature=protein_feature;type=Pfam")
        except RuntimeError as e:
            log("  domains:", e)
            return []
        seen, out = set(), []
        for d in sorted(res, key=lambda x: (x["start"], -x["end"])):
            lab = re.sub(r"\s*(domain|family)$", "", (d.get("description") or d.get("id") or "").strip(), flags=re.I)
            k = (d["start"], d["end"])
            if k in seen or not lab:
                continue
            seen.add(k)
            out.append([d["start"], d["end"], lab])
        return out


# ---------------------------------------------------------------- model helpers
def tx_seq(g, exons, seq):
    if seq is None:
        return None
    parts = seq.regions(g.chr, exons)
    if parts is None:
        return None
    if g.strand == "-":
        parts = [p.translate(COMP)[::-1] for p in parts]
    return parts


def cds_range(t):
    if not t.cds:
        return None
    return min(s for s, _ in t.cds), max(e for _, e in t.cds)


def walk(g, exons, p0, p1):
    """Genomic positions of exons from p0 to p1 (inclusive, in transcription
    order), as a list of (exon index, start, end) segments."""
    out = []
    inside = p0 is None
    for i, (s, e) in enumerate(exons):
        a, b = s, e
        if not inside:
            if s <= p0 <= e:
                inside = True
                if g.strand == "+":
                    a = p0
                else:
                    b = p0
            else:
                continue
        if p1 is not None and s <= p1 <= e:
            if g.strand == "+":
                b = p1
            else:
                a = p1
            out.append((i, a, b))
            break
        out.append((i, a, b))
    return out


def coding_before(g, t, pos, upto=True):
    """Coding bases of transcript t from the CDS start up to pos (upto=True,
    pos included) or before pos (upto=False)."""
    cr = cds_range(t)
    if not cr:
        return None
    n = 0
    for s, e in t.exons:
        lo, hi = max(s, cr[0]), min(e, cr[1])
        if lo > hi:
            continue
        if g.strand == "+":
            lim = pos if upto else pos - 1
            hi2 = min(hi, lim)
            if hi2 >= lo:
                n += hi2 - lo + 1
        else:
            lim = pos if upto else pos + 1
            lo2 = max(lo, lim)
            if hi >= lo2:
                n += hi - lo2 + 1
    return n


def in_exons(exons, p):
    return any(s <= p <= e for s, e in exons)


def exon_end3(g, ex):
    return ex[1] if g.strand == "+" else ex[0]


def exon_start5(g, ex):
    return ex[0] if g.strand == "+" else ex[1]


def snap(p, cands, w):
    if not cands:
        return p, False
    c = min(cands, key=lambda x: abs(x - p))
    return (c, True) if abs(c - p) <= w else (p, False)


def band_of(cyto, chrom, pos):
    for s, e, b in cyto.get(chrom.replace("chr", ""), []):
        if s < pos <= e:
            return chrom.replace("chr", "") + b
    return ""


def read_cyto(path):
    cyto, cen = collections.defaultdict(list), {}
    if not path:
        return cyto, cen
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for l in fh:
            p = l.rstrip("\n").split("\t")
            if len(p) < 5:
                continue
            c = p[0].replace("chr", "")
            cyto[c].append((int(p[1]), int(p[2]), p[3]))
            if p[4] == "acen":
                cen.setdefault(c, []).append((int(p[1]) + int(p[2])) / 2)
    return cyto, {c: sum(v) / len(v) for c, v in cen.items()}


def fmtc(chrom, p, s):
    return f"chr{chrom.replace('chr', '')}:{p:,} ({s})"


# ---------------------------------------------------------------- caller output
def parse_calls(path):
    """Gene pairs from CTAT-LR-Fusion, STAR-Fusion, JAFFA/JAFFAL or Arriba output."""
    txt = pathlib.Path(path).read_text().splitlines()
    rows = [l for l in txt if l.strip() and not l.startswith("##")]
    if not rows:
        return []
    tab = "\t" in rows[0]
    rd = csv.reader(rows, delimiter="\t" if tab else ",")
    h = [x.lstrip("#").strip().lower() for x in next(rd)]
    pairs = []
    for r in rd:
        d = dict(zip(h, r))
        if "fusionname" in d:
            a, b = (d.get("leftgene") or d["fusionname"].split("--")[0]), (d.get("rightgene") or d["fusionname"].split("--")[-1])
        elif "fusion genes" in d:
            a, b = (re.split(r"::?", d["fusion genes"]) + [""])[:2]
        elif "gene1" in d:
            a, b = d["gene1"], d["gene2"]
        else:
            sys.exit(f"{path}: unrecognised header")
        a, b = a.split("^")[0].split("(")[0].strip(), b.split("^")[0].split("(")[0].strip()
        if a and b and "," not in a + b and (a, b) not in pairs:
            pairs.append((a, b))
    return pairs


# ---------------------------------------------------------------- main work
def fusion_reads(bam, gA, gB, sample):
    """Reads with one alignment in each partner, oriented 5' partner first."""
    byA, byB = collections.defaultdict(list), collections.defaultdict(list)
    for a in fetch(bam, gA):
        byA[a.query_name].append(a)
    for a in fetch(bam, gB):
        byB[a.query_name].append(a)
    out, recip = [], 0
    for n in set(byA) & set(byB):
        aA = max(byA[n], key=lambda x: x.query_alignment_length)
        aB = max(byB[n], key=lambda x: x.query_alignment_length)
        if aA.reference_name == aB.reference_name and aA.reference_start == aB.reference_start:
            continue
        qa, qb = qspan(aA), qspan(aB)
        sense = (gA.strand == "+") != aA.is_reverse  # read is in mRNA orientation
        first_a = qa[0] < qb[0]
        if first_a != sense:
            recip += 1
            continue
        jA = aA.reference_end if gA.strand == "+" else aA.reference_start + 1
        jB = aB.reference_start + 1 if gB.strand == "+" else aB.reference_end
        out.append({"name": n, "sample": sample, "A": aA, "B": aB, "jA": jA, "jB": jB})
    return out, recip, byA, byB


def build(args):
    sheet = list(csv.DictReader(open(args.samples), delimiter="\t"))
    for r in sheet:
        for k in ("sample", "group", "bam"):
            if not r.get(k):
                sys.exit(f"{args.samples}: every row needs sample, group and bam")
        r["bam"] = str((pathlib.Path(args.samples).parent / r["bam"]).resolve()) if not pathlib.Path(r["bam"]).is_absolute() else r["bam"]
    pairs = []
    for f in args.fusion or []:
        a, b = re.split(r"::|--|:", f)[:2]
        pairs.append((a, b))
    for c in args.calls or []:
        pairs += [p for p in parse_calls(c) if p not in pairs]
    if not pairs:
        sys.exit("give --fusion GENE1::GENE2 or --calls caller_output")
    names = {x for p in pairs for x in p}
    log(f"reading {args.gtf} for {len(names)} genes")
    genes = read_gtf(args.gtf, names)
    cyto, cen = read_cyto(args.cytoband)
    seq = Seq(args.fasta, args.ensembl, args.cache)
    biot = set(args.collapse_biotypes.split(","))
    bams = {r["sample"]: open_bam(r["bam"]) for r in sheet}

    models = {"canonical": {"genes": {}, "fusions": {}}, "collapsed": {"genes": {}, "fusions": {}}}
    reads_out = {"canonical": {}, "collapsed": {}}
    samples = []
    for r in sheet:
        lib = float(r.get("mapped_millions") or 0) or round(bams[r["sample"]].mapped / 1e6, 3)
        samples.append({"id": r["sample"], "grp": r["group"], "lib": lib, "wt": {}, "c": {}, "cov": {"canonical": {}, "collapsed": {}}})
    calls = []
    groups = []
    for r in sheet:
        if r["group"] not in [g[0] for g in groups]:
            groups.append([r["group"], r.get("description", "") or "", (r.get("control") or "").lower() in ("yes", "true", "1", "y")])

    for a_name, b_name in pairs:
        gA, gB = genes[a_name], genes[b_name]
        fid = f"{a_name}::{b_name}"
        log(f"{fid}: collecting split reads")
        allr, recip_tot = [], 0
        per_aln = {}
        for s in samples:
            fr, rc, byA, byB = fusion_reads(bams[s["id"]], gA, gB, s["id"])
            allr += fr
            recip_tot += rc
            per_aln[s["id"]] = (byA, byB, {x["name"] for x in fr})
        log(f"  {len(allr)} fusion reads, {recip_tot} in the reciprocal orientation")
        if not allr:
            log(f"  no reads support {fid}; skipped")
            continue
        tA, tB = canonical(gA), canonical(gB)
        endsA = {exon_end3(gA, x) for t in gA.tx.values() for x in t.exons}
        startsB = {exon_start5(gB, x) for t in gB.tx.values() for x in t.exons}
        for x in allr:
            x["sA"], x["annA"] = snap(x["jA"], endsA, args.snap)
            x["sB"], x["annB"] = snap(x["jB"], startsB, args.snap)
        # novel junctions: cluster within the snap window around the most common position
        for side, ann in (("sA", "annA"), ("sB", "annB")):
            nov = collections.Counter(x[side] for x in allr if not x[ann])
            centres = []
            for p, _ in nov.most_common():
                if not any(abs(p - c) <= args.snap for c in centres):
                    centres.append(p)
            for x in allr:
                if not x[ann]:
                    x[side] = min(centres, key=lambda c: abs(c - x[side]))
        jun = collections.Counter((x["sA"], x["sB"]) for x in allr)
        keep = [k for k, n in jun.most_common() if n >= args.min_reads or (k[0] in endsA and k[1] in startsB and n >= 1)]
        dropped = sum(n for k, n in jun.items() if k not in keep)
        if not keep:
            log("  no junction reaches --min-reads; skipped")
            continue
        ids = [chr(65 + i) if i < 26 else f"J{i}" for i in range(len(keep))]
        isoid = dict(zip(keep, ids))

        # ---- protein and frame from the canonical transcripts
        exA_seq = tx_seq(gA, tA.exons, seq)
        exB_seq = tx_seq(gB, tB.exons, seq)
        cdsA, cdsB = cds_range(tA), cds_range(tB)
        lenA = (sum(e - s + 1 for s, e in tA.cds) // 3) if tA.cds else 0
        lenB = (sum(e - s + 1 for s, e in tB.cds) // 3) if tB.cds else 0
        domA = seq.domains(tA.protein)
        domB = seq.domains(tB.protein)
        cdnaA = "".join(exA_seq) if exA_seq else None
        cdnaB = "".join(exB_seq) if exB_seq else None

        def cdna_off(g, t, p):
            n = 0
            for s, e in t.exons:
                if s <= p <= e:
                    return n + (p - s if g.strand == "+" else e - p)
                n += e - s + 1
            return None

        def jlabel(g, t, j, side):
            """Exon number in the canonical transcript, with the offset when the
            junction is not at its boundary; 'n' when it is outside its exons."""
            for i, x in enumerate(t.exons):
                if x[0] <= j <= x[1]:
                    ref = exon_end3(g, x) if side == "a" else exon_start5(g, x)
                    d = (j - ref) * (1 if g.strand == "+" else -1)
                    return f"{i + 1}" + (f"({d:+d})" if d else ""), i + 1, True
            return "n", None, False

        iso_name, iso_desc = {}, {}
        for k in keep:
            la, na, okA = jlabel(gA, tA, k[0], "a")
            lb, nb, okB = jlabel(gB, tB, k[1], "b")
            iso_name[k] = f"{a_name[0]}{la};{b_name[0]}{lb}"
            iso_desc[k] = (f"{a_name} exon {la}" if okA else f"{a_name} unannotated donor {fmtc(gA.chr, k[0], gA.strand)}") + " → " + (
                f"{b_name} exon {lb}" if okB else f"{b_name} unannotated acceptor {fmtc(gB.chr, k[1], gB.strand)}")

        iso_info = {}
        for k in keep:
            jA, jB = k
            info = {"frame": "unk", "aRes": 0, "bFrom": 0, "tail": 0, "aa": 0, "note": ""}
            nA = coding_before(gA, tA, jA) if in_exons(tA.exons, jA) else None
            preB = coding_before(gB, tB, jB, upto=False) if in_exons(tB.exons, jB) else None
            inB = cdsB and cdsB[0] <= jB <= cdsB[1]
            if nA is not None and preB is not None and nA > 0:
                if inB:
                    frame = "in" if nA % 3 == preB % 3 else "fs"
                else:
                    frame = "fs"
                    if cdnaB is not None and cdsB:
                        # 5' UTR junction: in frame if B's start codon is reached in frame
                        oj, oc = cdna_off(gB, tB, jB), cdna_off(gB, tB, cdsB[0] if gB.strand == "+" else cdsB[1])
                        if oj is not None and oc is not None and oc >= oj and (nA + oc - oj) % 3 == 0:
                            frame, preB = "in", 0
                info["frame"] = frame
                info["aRes"] = nA // 3 + (1 if nA % 3 else 0)
                if frame == "in":
                    info["bFrom"] = preB // 3 + 1 + (1 if preB % 3 else 0)
                    info["aa"] = info["aRes"] + max(0, lenB - info["bFrom"] + 1)
                if cdnaA and cdnaB:
                    oA, oB = cdna_off(gA, tA, jA), cdna_off(gB, tB, jB)
                    cs = cdna_off(gA, tA, cdsA[0] if gA.strand == "+" else cdsA[1])
                    if None not in (oA, oB, cs):
                        a_part, b_part = cdnaA[cs:oA + 1], cdnaB[oB:]
                        prot, stop = translate(a_part + b_part)
                        info["aa"] = len(prot)
                        if frame == "fs":
                            info["tail"] = max(0, len(prot) - info["aRes"])
                        ph = len(a_part) % 3
                        a_show = a_part[-(27 + ph):] if len(a_part) >= 27 + ph else a_part
                        info["seq"] = {"a": a_show, "b": b_part[:30], "aFirst": (len(a_part) - len(a_show)) // 3 + 1}
                        if frame == "in":
                            info["seq"]["bFrom"] = info["bFrom"]
                        info["seqtxt"] = (f"{a_name} contributes {len(a_part)} coding nt ({len(a_part) % 3 and 'a split codon at the junction' or 'ends on a codon boundary'}). "
                                          + (f"{b_name} is read in its own frame from residue {info['bFrom']}." if frame == "in" else f"{b_name} is read out of frame and a stop codon follows after {info['tail']} residues.")
                                          + " Sequence from the reference genome, not from the reads.")
            keptB = [d[2] for d in domB if info["frame"] == "in" and d[0] >= info["bFrom"]]
            keptA = [d[2] for d in domA if d[1] <= info["aRes"]]
            kin = [d for d in keptB if "kinase" in d.lower()]
            info["note"] = ((f"{b_name} kinase retained" if kin else f"{b_name} {', '.join(keptB[:2])} retained") if keptB else (f"no {b_name} protein" if info["frame"] == "fs" else ("frame not determined" if info["frame"] == "unk" else f"{b_name} C-terminus")))
            info["keptA"], info["keptB"] = keptA, keptB
            iso_info[k] = info

        # ---- shared descriptive text
        bandA, bandB = band_of(cyto, gA.chr, gA.start), band_of(cyto, gB.chr, gB.start)
        main = keep[0]
        same = gA.chr == gB.chr
        if same:
            dist = abs(gA.start - gB.start)
            dtxt = f"≈{dist / 1e6:.1f} Mb" if dist > 1e6 else f"≈{dist / 1e3:.0f} kb"
            if gA.strand != gB.strand:
                event, evs = f"inversion on chromosome {gA.chr.replace('chr', '')}, {dtxt}", "inversion"
            else:
                event, evs = f"deletion, duplication or read-through on chromosome {gA.chr.replace('chr', '')}, {dtxt}", "same strand, same chromosome"
        else:
            c1, c2 = sorted([(gA.chr.replace("chr", ""), bandA), (gB.chr.replace("chr", ""), bandB)], key=lambda x: (not x[0].isdigit(), int(x[0]) if x[0].isdigit() else 99))
            b1, b2 = c1[1][len(c1[0]):], c2[1][len(c2[0]):]
            event = f"t({c1[0]};{c2[0]})({b1};{b2}) or insertion; not resolved by RNA"
            evs, dtxt = f"translocation t({c1[0]};{c2[0]})", "different chromosomes"
        nAx, nBx = len(tA.exons), len(tB.exons)
        rr = sum(1 for x in allr if x["annA"] and x["annB"])

        # ---- per model
        for mname in ("canonical", "collapsed"):
            if mname == "canonical":
                eA, eB = list(tA.exons), list(tB.exons)
                txA, txB = tA.id, tB.id
                ncA = ncB = 1
            else:
                cutsA = [(j + 1 if gA.strand == "+" else j) for j, _ in keep]
                cutsB = [(j if gB.strand == "+" else j + 1) for _, j in keep]
                eA, ncA = flatten(gA, biot, cutsA)
                eB, ncB = flatten(gB, biot, cutsB)
                txA, txB = f"collapsed · {ncA} transcripts", f"collapsed · {ncB} transcripts"

            def locate(g, exons, j, side):
                """Exon index (1-based) holding the junction and the kept length
                when the junction is inside the exon."""
                for i, (s, e) in enumerate(exons):
                    if s <= j <= e:
                        if side == "a":
                            keepn = (j - s + 1) if g.strand == "+" else (e - j + 1)
                            return i + 1, (None if keepn == e - s + 1 else keepn)
                        keepn = (e - j + 1) if g.strand == "+" else (j - s + 1)
                        return i + 1, (None if keepn == e - s + 1 else keepn)
                # intronic: nearest upstream exon for A, downstream for B
                if side == "a":
                    up = [i + 1 for i, x in enumerate(exons) if (exon_end3(g, x) < j if g.strand == "+" else exon_end3(g, x) > j)]
                    return (up[-1] if up else 1), None
                dn = [i + 1 for i, x in enumerate(exons) if (exon_start5(g, x) > j if g.strand == "+" else exon_start5(g, x) < j)]
                return (dn[0] if dn else len(exons)), None

            loc = {k: (locate(gA, eA, k[0], "a"), locate(gB, eB, k[1], "b")) for k in keep}
            aMax = max(l[0][0] for l in loc.values())
            bMin = min(l[1][0] for l in loc.values())
            (_, aCutM), (_, bCutM) = loc[main]
            aCut = {loc[main][0][0]: aCutM} if aCutM and loc[main][0][0] == aMax else {}
            bCut = {loc[main][1][0]: bCutM} if bCutM and loc[main][1][0] == bMin else {}

            # transcript layout, as the viewer builds it
            lay, c = [], 0
            for n in range(1, aMax + 1):
                s, e = eA[n - 1]
                L = aCut.get(n) or (e - s + 1)
                gs, ge = (s, s + L - 1) if gA.strand == "+" else (e - L + 1, e)
                lay.append(("a", n, c, c + L, gs, ge))
                c += L
            J = c
            for n in range(bMin, len(eB) + 1):
                s, e = eB[n - 1]
                L = bCut.get(n) or (e - s + 1)
                gs, ge = (e - L + 1, e) if gB.strand == "+" else (s, s + L - 1)
                lay.append(("b", n, c, c + L, gs, ge))
                c += L

            def to_tx(blocks, side, strand):
                parts = []
                for g, n, ts, te, gs, ge in lay:
                    if g != side:
                        continue
                    for bs, be in blocks:
                        lo, hi = max(bs, gs), min(be, ge)
                        if lo > hi:
                            continue
                        if strand == "+":
                            parts.append([ts + lo - gs, ts + hi - gs + 1, g])
                        else:
                            parts.append([ts + ge - hi, ts + ge - lo + 1, g])
                return parts

            def tpos(p, side, strand):
                for g, n, ts, te, gs, ge in lay:
                    if g == side and gs <= p <= ge:
                        return ts + (p - gs if strand == "+" else ge - p)
                return None

            # isoforms
            isos = []
            for k in keep:
                (aJ, _), (bJ, _) = loc[k]
                inf = iso_info[k]
                ra = [x for x in allr if (x["sA"], x["sB"]) == k]
                if mname == "canonical":
                    pa, pb = list(range(1, aJ + 1)), list(range(bJ, len(eB) + 1))
                else:
                    # bins of the canonical transcript, plus bins a quarter of the reads use
                    def used(side, g, exons, rng_, al):
                        res = []
                        for n in rng_:
                            s, e = exons[n - 1]
                            if any(s <= ts and te <= e for ts, te in (tA.exons if side == "a" else tB.exons)) or any(max(s, ts) <= min(e, te) for ts, te in (tA.exons if side == "a" else tB.exons)):
                                res.append(n)
                                continue
                            cov = sum(1 for x in ra if any(max(s, bs) <= min(e, be) for bs, be in parse_aln(x[al])[0]))
                            if ra and cov / len(ra) >= 0.25:
                                res.append(n)
                        return res
                    pa = used("a", gA, eA, range(1, aJ + 1), "A")
                    pb = used("b", gB, eB, range(bJ, len(eB) + 1), "B")
                    if aJ not in pa:
                        pa.append(aJ)
                    if bJ not in pb:
                        pb.insert(0, bJ)
                name = iso_name[k]
                desc = iso_desc[k] + (f" · bins {pa[0]}–{aJ} → {bJ}–{pb[-1]}" if mname == "collapsed" else "")
                iso = {"id": isoid[k], "name": name, "desc": desc, "a": pa, "b": pb, "frame": inf["frame"], "aRes": inf["aRes"],
                       "aa": inf["aa"], "note": inf["note"], "jA": k[0], "jB": k[1]}
                if inf["frame"] == "in":
                    iso["bFrom"] = inf["bFrom"]
                if inf["frame"] == "fs" and inf["tail"]:
                    iso["tail"] = inf["tail"]
                isos.append(iso)

            # genes
            for g, t, exs, tx, dom, ln, band, keyA in ((gA, tA, eA, txA, domA, lenA, bandA, True), (gB, tB, eB, txB, domB, lenB, bandB, False)):
                keys = ["a", "a30"] if keyA else ["b", "b28", "b60"]
                models[mname]["genes"][g.name] = {
                    "nm": g.name, "chr": g.chr.replace("chr", ""), "band": band or g.chr, "pos": round(g.start / 1e6, 2), "strand": g.strand,
                    "tx": tx, "len": ln or 1, "ex": [e - s + 1 for s, e in exs], "gx": [[s, e] for s, e in exs],
                    "dom": [[d[0], d[1], d[2], keys[i % len(keys)]] for i, d in enumerate(dom)], "id": g.id, "canon": t.id}

            mainiso = isos[0]
            ia = iso_info[main]
            fu = {
                "a": a_name, "b": b_name, "title": fid,
                "variant": f"{mainiso['name']} ({iso_desc[main]})",
                "junction": f"{fmtc(gA.chr, main[0], gA.strand)} → {fmtc(gB.chr, main[1], gB.strand)}",
                "jtype": ("annotated exon boundary on both sides" if main[0] in endsA and main[1] in startsB else "at least one side is not an annotated exon boundary"),
                "event": event, "evShort": evs, "dist": dtxt,
                "brk": [f"break in {a_name} downstream of exon {loc[main][0][0]}", f"break in {b_name} upstream of exon {loc[main][1][0]}"],
                "align": ({"aRes": ia["aRes"], "bFrom": ia["bFrom"]} if ia["frame"] == "in" else None), "mech": False,
                "chips": [["ok" if ia["frame"] == "in" else "", {"in": "In frame", "fs": "Frameshift", "unk": "Frame not determined"}[ia["frame"]]]]
                         + ([["ok", f"{b_name} {'kinase domain' if any('kinase' in d.lower() for d in ia['keptB']) else ia['keptB'][-1]} retained"]] if ia["keptB"] else [])
                         + ([["nov", f"{len(keep)} junctions"]] if len(keep) > 1 else []),
                "iso": isos, "aCut": aCut or None, "bCut": bCut or None,
                "seq": {isoid[k]: iso_info[k]["seq"] for k in keep if "seq" in iso_info[k]},
                "seqcap": {isoid[k]: iso_info[k].get("seqtxt", "") for k in keep},
                "capG": [f"Genomic context. {a_name} ({bandA}, {('plus' if gA.strand == '+' else 'minus')} strand) and {b_name} ({bandB}, {('plus' if gB.strand == '+' else 'minus')} strand)"
                         + (f" are {dtxt} apart on the same chromosome." if same else " are on different chromosomes, so the fusion needs a translocation or an insertion; RNA alone cannot tell which."),
                         f"Fusion transcript, drawn 5′→3′: {a_name} exons 1–{loc[main][0][0]} are spliced to {b_name} exons {loc[main][1][0]}–{len(eB)}. The genomic breakpoints lie in the introns and are spliced out."],
                "checks": [["p" if rr == len(allr) else "i", f"{rr} of {len(allr)} reads join annotated exon boundaries on both sides (within ±{args.snap} nt)"],
                           ["p" if not same else "i", "Inter-chromosomal, so it cannot be a read-through" if not same else f"Same chromosome, {dtxt} apart: rule out read-through"],
                           ["i", f"{recip_tot} reads in the reciprocal orientation ({b_name}::{a_name})" if recip_tot else f"No reads in the reciprocal orientation ({b_name}::{a_name})"]]
                          + ([["i", f"{dropped} reads at junctions seen fewer than {args.min_reads} times were left out"]] if dropped else []),
                "clin": [f"No curated clinical annotation in reports built from data. Look up {fid} in Mitelman, COSMIC or ChimerDB.",
                         f"Annotation: {pathlib.Path(args.gtf).name}; canonical transcripts {tA.id} and {tB.id}" + ("; domains from Pfam via Ensembl." if (domA or domB) else ".")],
                "lostB": "",
            }
            models[mname]["fusions"][fid] = fu

            # reads per sample
            for s in samples:
                rs = [x for x in allr if x["sample"] == s["id"] and (x["sA"], x["sB"]) in isoid]
                cnt = collections.Counter(isoid[(x["sA"], x["sB"])] for x in rs)
                if cnt:
                    s["c"][fid] = dict(cnt)
                out = []
                for x in rs[: args.max_reads]:
                    bA, evA = parse_aln(x["A"])
                    bB, evB = parse_aln(x["B"])
                    P = to_tx(bA, "a", gA.strand) + to_tx(bB, "b", gB.strand)
                    P.sort(key=lambda p: p[0])
                    M = []
                    for p in P:
                        if M and p[0] <= M[-1][1] + 1 and p[2] == M[-1][2]:
                            M[-1][1] = max(M[-1][1], p[1])
                        else:
                            M.append(p)
                    if not M:
                        continue
                    sgnA = 1 if gA.strand == "+" else -1
                    off = max(-4, min(4, (x["jA"] - x["sA"]) * sgnA))
                    mm = [t for t in (tpos(p, "a", gA.strand) for p in evA) if t is not None] + [t for t in (tpos(p, "b", gB.strand) for p in evB) if t is not None]
                    idn = [v for v in (identity(x["A"]), identity(x["B"])) if v is not None]
                    a5 = sum(p[1] - p[0] for p in M if p[2] == "a")
                    a3 = sum(p[1] - p[0] for p in M if p[2] == "b")
                    out.append({"iso": isoid[(x["sA"], x["sB"])], "s": M[0][0], "e": M[-1][1], "off": off, "P": M, "mm": mm[:60], "len": a5 + a3, "a5": a5, "a3": a3,
                                "idn": round(sum(idn) / len(idn), 1) if idn else 95.0, "G": [[b0, b1, "a"] for b0, b1 in bA] + [[b0, b1, "b"] for b0, b1 in bB],
                                "jA": x["jA"], "jB": x["jB"], "q": x["name"][:12]})
                out.sort(key=lambda r: (r["iso"], r["s"]))
                reads_out[mname].setdefault(s["id"], {})[fid] = out
                # wild-type reads and exon coverage
                byA, byB, fnames = per_aln[s["id"]]
                for g, by, exs in ((gA, byA, eA), (gB, byB, eB)):
                    cov = [0] * (len(exs) + 1)
                    wt = 0
                    tex = (tA if g is gA else tB).exons
                    for nm_, al in by.items():
                        bl = [b for a in al for b in parse_aln(a)[0]]
                        if nm_ not in fnames and any(max(bs, ts) <= min(be, te) for bs, be in bl for ts, te in tex):
                            wt += 1
                        for i, (es, ee) in enumerate(exs):
                            if any(min(be, ee) - max(bs, es) >= 9 for bs, be in bl):
                                cov[i + 1] += 1
                    if mname == "canonical":
                        s["wt"][g.name] = wt
                    s["cov"][mname][g.name] = cov
            if mname == "canonical":
                for s in samples:
                    n = sum(s["c"].get(fid, {}).values())
                    if n:
                        calls.append({"sample": s["id"], "key": fid, "a": a_name, "b": b_name,
                                      "abp": fmtc(gA.chr, main[0], gA.strand), "bbp": fmtc(gB.chr, main[1], gB.strand), "reads": n,
                                      "type": f"{len(s['c'][fid])} junction{'s' if len(s['c'][fid]) > 1 else ''} · split reads"})
        log(f"  isoforms: " + ", ".join(f"{isoid[k]} {iso_info[k]['frame']} ({jun[k]} reads)" for k in keep))

    if not calls:
        sys.exit("no fusion reads found in any sample")
    chroms = {}
    for g in genes.values():
        c = g.chr.replace("chr", "")
        ln = None
        for b in bams.values():
            cc = contig(b, g.chr)
            if cc:
                ln = b.get_reference_length(cc)
                break
        if ln:
            chroms[c] = [round(ln / 1e6, 2), round(cen.get(c, ln / 2) / 1e6, 2)]
    ds = {"junctura": 1, "generator": f"junctura-report {VERSION}", "title": args.title, "assay": args.assay, "ref": args.reference,
          "kick": args.title, "footer": args.footer or f"Reads from {len(samples)} BAM files. Annotation: {pathlib.Path(args.gtf).name}.",
          "chroms": chroms, "groups": groups, "samples": samples, "models": models, "reads": reads_out, "calls": calls}
    return ds


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gtf", required=True, help="gene annotation (GTF, may be gzipped)")
    ap.add_argument("--samples", required=True, help="TSV with sample, group, bam [, mapped_millions, control, description]")
    ap.add_argument("--fusion", action="append", help="fusion to report, e.g. BCR::ABL1 (5' partner first); repeatable")
    ap.add_argument("--calls", action="append", help="caller output to take fusions from (CTAT-LR-Fusion, STAR-Fusion, JAFFA, Arriba)")
    ap.add_argument("--fasta", help="indexed genome FASTA, for junction sequence and protein")
    ap.add_argument("--ensembl", action="store_true", help="fetch sequence and Pfam domains from rest.ensembl.org (GRCh38)")
    ap.add_argument("--cytoband", help="UCSC cytoBand file, for chromosome bands")
    ap.add_argument("--cache", default=".junctura-cache", help="cache folder for Ensembl requests")
    ap.add_argument("--collapse-biotypes", default="protein_coding,nonsense_mediated_decay", help="transcript biotypes merged into the collapsed model, or 'all'")
    ap.add_argument("--snap", type=int, default=12, help="snap read junctions to annotated exon boundaries within this many nt")
    ap.add_argument("--min-reads", type=int, default=2, help="reads needed for an unannotated junction")
    ap.add_argument("--max-reads", type=int, default=400, help="reads kept per sample and fusion for drawing (counts use all)")
    ap.add_argument("--title", default="Junctura Viewer report")
    ap.add_argument("--assay", default="long-read RNA")
    ap.add_argument("--reference", default="GRCh38")
    ap.add_argument("--footer")
    ap.add_argument("-o", "--out", default="junctura.json", help="dataset JSON to write")
    ap.add_argument("--html", help="also write a copy of the viewer with the dataset embedded")
    ap.add_argument("--viewer", default=str(pathlib.Path(__file__).resolve().parent.parent / "app" / "index.html"), help="viewer to embed into")
    args = ap.parse_args()
    ds = build(args)
    txt = json.dumps(ds, separators=(",", ":"))
    pathlib.Path(args.out).write_text(txt)
    log(f"wrote {args.out} ({len(txt) / 1e6:.1f} MB)")
    if args.html:
        html = pathlib.Path(args.viewer).read_text()
        tag = '<script type="application/json" id="jdata">' + txt.replace("</", "<\\/") + "</script>\n"
        if "<script>\n{" not in html:
            sys.exit("viewer file not recognised")
        html = html.replace("<script>\n{", tag + "<script>\n{", 1)
        pathlib.Path(args.html).write_text(html)
        log(f"wrote {args.html}")


if __name__ == "__main__":
    main()
