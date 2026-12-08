"""A tiny synthetic data set whose answer is known by construction.

GA (chrA, +) exons 1001-1200, 3001-3150, 5001-5300; CDS 1051-5201 (167 aa)
GB (chrB, +) exons 2001-2100, 4001-4200, 6001-6500; CDS 2050-6301 (184 aa)

Fusion reads join GA exon 2 (ends 3150) to GB exon 2 (starts 4001). GA gives
300 coding nt (phase 0) and GB has 51 coding nt before exon 2 (phase 0), so the
fusion is in frame: GA residues 1-100, then GB from residue 18, 267 aa in all.
"""
import pathlib
import subprocess
import sys

import pysam
import pytest

GTF = """\
chrA\ttest\tgene\t1001\t5300\t.\t+\t.\tgene_id "GA1"; gene_name "GA";
chrA\ttest\ttranscript\t1001\t5300\t.\t+\t.\tgene_id "GA1"; gene_name "GA"; transcript_id "TA1"; transcript_biotype "protein_coding"; tag "Ensembl_canonical";
chrA\ttest\texon\t1001\t1200\t.\t+\t.\tgene_id "GA1"; gene_name "GA"; transcript_id "TA1"; exon_number "1";
chrA\ttest\texon\t3001\t3150\t.\t+\t.\tgene_id "GA1"; gene_name "GA"; transcript_id "TA1"; exon_number "2";
chrA\ttest\texon\t5001\t5300\t.\t+\t.\tgene_id "GA1"; gene_name "GA"; transcript_id "TA1"; exon_number "3";
chrA\ttest\tCDS\t1051\t1200\t.\t+\t0\tgene_id "GA1"; gene_name "GA"; transcript_id "TA1"; protein_id "PA1";
chrA\ttest\tCDS\t3001\t3150\t.\t+\t0\tgene_id "GA1"; gene_name "GA"; transcript_id "TA1"; protein_id "PA1";
chrA\ttest\tCDS\t5001\t5201\t.\t+\t0\tgene_id "GA1"; gene_name "GA"; transcript_id "TA1"; protein_id "PA1";
chrB\ttest\tgene\t2001\t6500\t.\t+\t.\tgene_id "GB1"; gene_name "GB";
chrB\ttest\ttranscript\t2001\t6500\t.\t+\t.\tgene_id "GB1"; gene_name "GB"; transcript_id "TB1"; transcript_biotype "protein_coding"; tag "Ensembl_canonical";
chrB\ttest\texon\t2001\t2100\t.\t+\t.\tgene_id "GB1"; gene_name "GB"; transcript_id "TB1"; exon_number "1";
chrB\ttest\texon\t4001\t4200\t.\t+\t.\tgene_id "GB1"; gene_name "GB"; transcript_id "TB1"; exon_number "2";
chrB\ttest\texon\t6001\t6500\t.\t+\t.\tgene_id "GB1"; gene_name "GB"; transcript_id "TB1"; exon_number "3";
chrB\ttest\tCDS\t2050\t2100\t.\t+\t0\tgene_id "GB1"; gene_name "GB"; transcript_id "TB1"; protein_id "PB1";
chrB\ttest\tCDS\t4001\t4200\t.\t+\t0\tgene_id "GB1"; gene_name "GB"; transcript_id "TB1"; protein_id "PB1";
chrB\ttest\tCDS\t6001\t6301\t.\t+\t0\tgene_id "GB1"; gene_name "GB"; transcript_id "TB1"; protein_id "PB1";
"""

TUMOUR, NORMAL = "Patient 7 · tumour", "Patient 7 · normal"


def _seg(hdr, name, chrom, pos0, cigar, flag=0, sa=None):
    a = pysam.AlignedSegment(hdr)
    a.query_name, a.flag, a.reference_id, a.reference_start = name, flag, hdr.get_tid(chrom), pos0
    a.mapping_quality, a.cigarstring = 60, cigar
    n = a.infer_query_length()
    a.query_sequence = "ACGT" * (n // 4) + "A" * (n % 4)
    a.query_qualities = pysam.qualitystring_to_array("I" * n)
    a.set_tag("NM", 3)
    if sa:
        a.set_tag("SA", sa)
    return a


def _bam(path, n_fusion, n_wt):
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "chrA", "LN": 20000}, {"SN": "chrB", "LN": 20000}]})
    tmp = str(path) + ".tmp.bam"
    with pysam.AlignmentFile(tmp, "wb", header=hdr) as out:
        for i in range(n_fusion):
            nm = f"fus{i}"
            out.write(_seg(hdr, nm, "chrA", 1100, "100M1800N150M250S", sa="chrB,4001,+,250S200M1800N50M,60,3;"))
            out.write(_seg(hdr, nm, "chrB", 4000, "250S200M1800N50M", flag=2048, sa="chrA,1101,+,100M1800N150M250S,60,3;"))
        for i in range(n_wt):
            out.write(_seg(hdr, f"wtA{i}", "chrA", 1100, "100M1800N150M1850N200M"))
            out.write(_seg(hdr, f"wtB{i}", "chrB", 2010, "90M1900N200M1800N100M"))
    pysam.sort("-o", str(path), tmp)
    pathlib.Path(tmp).unlink()
    pysam.index(str(path))


@pytest.fixture(scope="session")
def synth(tmp_path_factory):
    d = tmp_path_factory.mktemp("synth")
    (d / "genes.gtf").write_text(GTF)
    (d / "bam").mkdir()
    _bam(d / "bam" / "t.bam", 5, 3)
    _bam(d / "bam" / "n.bam", 0, 4)
    (d / "calls").mkdir()
    (d / "calls" / "t.tsv").write_text("#FusionName\tnum_LR\tLeftGene\tLeftBreakpoint\tRightGene\tRightBreakpoint\tSpliceType\n"
                                       "GA--GB\t5\tGA\tchrA:3150:+\tGB\tchrB:4001:+\tONLY_REF_SPLICE\n"
                                       "GX--GY\t2\tGX\tchrC:10:+\tGY\tchrD:20:+\tINCL_NON_REF_SPLICE\n")
    (d / "samples.tsv").write_text("sample\tgroup\tcontrol\tbam\tcalls\tmapped_millions\tpatient\ttissue\n"
                                   f"{TUMOUR}\ttumour\tno\tbam/t.bam\tcalls/t.tsv\t1.5\tP7\tcolon\n"
                                   f"{NORMAL}\tnormal\tyes\tbam/n.bam\t\t2\tP7\tcolon\n")
    return d


def run_report(d, *extra, out="report.json"):
    cmd = [sys.executable, "-m", "junctura", "report", "--gtf", str(d / "genes.gtf"), "--samples", str(d / "samples.tsv"), "-o", str(d / out), *extra]
    return subprocess.run(cmd, capture_output=True, text=True)
