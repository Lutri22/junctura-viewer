"""End to end: junctura report on the synthetic data set in conftest.py."""
import json
import shutil

import pytest

from conftest import NORMAL, TUMOUR, run_report


@pytest.fixture(scope="module")
def rep(synth):
    r = run_report(synth, "--html", str(synth / "report.html"))
    assert r.returncode == 0, r.stderr
    return json.loads((synth / "report.json").read_text())


def test_samples_come_from_the_sheet(rep):
    s = {x["id"]: x for x in rep["samples"]}
    assert list(s) == [TUMOUR, NORMAL]
    assert s[TUMOUR]["grp"] == "tumour" and s[NORMAL]["grp"] == "normal"
    assert s[TUMOUR]["meta"] == {"patient": "P7", "tissue": "colon"}
    assert s[TUMOUR]["lib"] == 1.5
    assert rep["groups"] == [["tumour", "", False], ["normal", "", True]]


def test_fusion_reads_and_wild_type(rep):
    s = {x["id"]: x for x in rep["samples"]}
    assert s[TUMOUR]["c"] == {"GA::GB": {"A": 5}}
    assert s[NORMAL]["c"] == {}
    assert s[TUMOUR]["wt"] == {"GA": 3, "GB": 3}
    assert s[NORMAL]["wt"] == {"GA": 4, "GB": 4}
    # fusion reads cover GA exons 1-2 and GB exons 2-3; wild-type reads cover all exons
    assert s[TUMOUR]["cov"]["canonical"]["GA"] == [0, 8, 8, 3]
    assert s[TUMOUR]["cov"]["canonical"]["GB"] == [0, 3, 8, 8]


def test_isoform_frame_and_protein(rep):
    fu = rep["models"]["canonical"]["fusions"]["GA::GB"]
    (iso,) = fu["iso"]
    assert (iso["name"], iso["jA"], iso["jB"]) == ("G2;G2", 3150, 4001)
    assert (iso["frame"], iso["aRes"], iso["bFrom"], iso["aa"]) == ("in", 100, 18, 267)
    assert iso["a"] == [1, 2] and iso["b"] == [2, 3]
    g = rep["models"]["canonical"]["genes"]
    assert (g["GA"]["len"], g["GB"]["len"]) == (167, 184)


def test_reads_on_transcript_and_genome(rep):
    rs = rep["reads"]["canonical"][TUMOUR]["GA::GB"]
    assert len(rs) == 5
    r = rs[0]
    # GA exon 1 is 200 nt (read starts 100 nt in), exon 2 150 nt; GB exon 2 200 nt, then 50 nt of exon 3
    assert r["P"] == [[100, 350, "a"], [350, 600, "b"]]
    assert r["G"] == [[1101, 1200, "a"], [3001, 3150, "a"], [4001, 4200, "b"], [6001, 6050, "b"]]
    assert (r["a5"], r["a3"], r["off"]) == (250, 250, 0)


def test_collapsed_model(rep):
    g = rep["models"]["collapsed"]["genes"]
    assert g["GA"]["gx"] == [[1001, 1200], [3001, 3150], [5001, 5300]]
    assert rep["models"]["collapsed"]["fusions"]["GA::GB"]["iso"][0]["frame"] == "in"


def test_caller_output_belongs_to_its_sample(rep):
    s = {x["id"]: x for x in rep["samples"]}
    assert [c["fusion"] for c in s[TUMOUR]["calls"]] == ["GA::GB", "GX::GY"]
    assert s[NORMAL]["calls"] == []
    rows = {(c["sample"], c["a"] + "::" + c["b"]): c for c in rep["calls"]}
    assert rows[(TUMOUR, "GA::GB")]["reads"] == 5 and "CTAT-LR-Fusion 5" in rows[(TUMOUR, "GA::GB")]["type"]
    assert rows[(TUMOUR, "GX::GY")]["nosup"] and rows[(TUMOUR, "GX::GY")]["key"] is None
    assert (NORMAL, "GA::GB") not in rows


JAFFAL_HEAD = ("sample,fusion genes,chrom1,base1,strand1,chrom2,base2,strand2,gap (kb),spanning pairs,spanning reads,"
               "inframe,aligns,rearrangement,contig,contig break,classification,geneCounts1,geneCounts2,known mitelman,"
               "known cosmic,cosmic tier,gtex samples\n")


def test_merged_caller_output_is_matched_by_sample_name(synth):
    # JAFFAL names samples after the input file: "<name>.fastq" for <name>.fastq.gz
    f = synth / "jaffal_merged.csv"
    f.write_text(JAFFAL_HEAD
                 + f"{TUMOUR}.fastq,GA::GB,chrA,3150,+,chrB,4001,+,inf,0,5,TRUE,TRUE,TRUE,c1,120,HighConfidence,1,1,-,-,-,0\n"
                 + "someone_else.fastq,GA::GB,chrA,3150,+,chrB,4001,+,inf,0,2,TRUE,TRUE,TRUE,c2,120,HighConfidence,1,1,-,-,-,0\n",
                 encoding="utf-8")
    r = run_report(synth, "--calls", str(f), out="merged.json")
    assert r.returncode == 0, r.stderr
    s = {x["id"]: x for x in json.loads((synth / "merged.json").read_text())["samples"]}
    jaffa = [c for c in s[TUMOUR]["calls"] if "JAFFA" in c["caller"]]
    assert [(c["fusion"], c["reads"]) for c in jaffa] == [("GA::GB", 5)]
    assert not any("JAFFA" in c["caller"] for c in s[NORMAL]["calls"])
    assert "someone_else.fastq" in r.stderr


def test_threads_give_the_same_report(synth, rep):
    r = run_report(synth, "--threads", "2", out="report2.json")
    assert r.returncode == 0, r.stderr
    assert json.loads((synth / "report2.json").read_text()) == rep


def test_html_has_the_report(synth, rep):
    html = (synth / "report.html").read_text()
    assert 'id="jdata"' in html and TUMOUR in html


def test_sheet_errors_are_reported(synth, tmp_path):
    for f in ("genes.gtf", "samples.tsv"):
        shutil.copy(synth / f, tmp_path / f)
    shutil.copytree(synth / "bam", tmp_path / "bam")
    shutil.copytree(synth / "calls", tmp_path / "calls")
    (tmp_path / "bam" / "n.bam.bai").unlink()
    sheet = (tmp_path / "samples.tsv").read_text().splitlines()
    sheet.append(sheet[1])  # the tumour row again
    (tmp_path / "samples.tsv").write_text("\n".join(sheet) + "\n")
    r = run_report(tmp_path, "--fusion", "GA::GB")
    assert r.returncode != 0
    assert "also on line 2" in r.stderr
    assert "n.bam has no index" in r.stderr
