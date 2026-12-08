# Reports from real reads

Caller output alone gives the junction and its support. For the other views (isoforms, reads, exon expression, protein and junction sequence) Junctura Viewer needs the reads and a gene annotation. The `junctura` command reads these and writes a report that the viewer opens.

## Install

Python 3.10 or later on Linux or macOS (Windows through WSL). pysam is easiest from bioconda, then the package from this repository:

```bash
micromamba create -n junctura -c conda-forge -c bioconda python=3.12 pysam samtools
micromamba activate junctura
pip install /path/to/junctura-viewer      # or: pip install dist/junctura_viewer-*.whl
junctura --version
```

| Command | Does |
| --- | --- |
| `junctura report` | builds a report from BAM files and a GTF (options below) |
| `junctura view [report.json] [--open]` | writes the viewer as one HTML file, with the report built in |
| `junctura calls FILE` | lists the fusions in caller output |

## Inputs

| Input | Option | Notes |
| --- | --- | --- |
| Gene annotation | `--gtf` | GTF, may be gzipped. Ensembl and GENCODE work. Only the fusion partners are read. |
| Samples | `--samples` | The sample sheet: which files belong to which sample (below). |
| Alignments | in the sample sheet | Coordinate-sorted and indexed BAM or CRAM with split alignments carrying SA tags, as written by minimap2. Local paths or URLs. |
| Fusions | `--fusion BCR::ABL1`, `--calls file`, or the `calls` column of the sheet | 5′ partner first. Caller output can be CTAT-LR-Fusion, STAR-Fusion, JAFFA/JAFFAL or Arriba. |
| Sequence and domains | `--ensembl` or `--fasta genome.fa` | Optional. Adds the junction sequence, the translated protein, and Pfam domains (Ensembl only). `--ensembl` sends gene region coordinates and protein IDs to rest.ensembl.org; nothing else leaves the computer. |
| Chromosome bands | `--cytoband cytoBand.txt.gz` | Optional, from UCSC. |

## The sample sheet

The sample sheet says which files belong to which sample. Names, groups and extra columns are yours: they appear in the report exactly as written. TSV or CSV, with a header row; column names are not case-sensitive; relative paths are relative to the sheet.

| Column | | Meaning |
| --- | --- | --- |
| `sample` | required | any name, unique, for example `Patient 7 · tumour` |
| `bam` | required | indexed BAM or CRAM (`.bai`, `.csi` or `.crai` next to it); a path or a URL (https, s3, ftp) |
| `group` | optional | for example `tumour`, `normal`, `treated`; samples without one form a single group |
| `control` | optional | `yes` marks a control group; controls are drawn hollow and checked for absence of the fusion |
| `calls` | optional | caller output for this sample; several files separated by `;` |
| `mapped_millions` | optional | mapped reads in the whole BAM, in millions, for reads per million; read from the index when left out |
| `group_description` | optional | shown under the group name |
| anything else | optional | metadata such as patient, tissue, treatment or batch; shown in the summary and the sample table |

```
sample	group	control	bam	calls	patient	treatment
P7 tumour	tumour	no	bam/p7_t.bam	calls/p7_t.ctat.tsv;calls/p7_t.jaffal.csv	P7	none
P7 normal	normal	yes	bam/p7_n.bam		P7	none
P7 week 4	treated	no	s3://my-bucket/p7_w4.bam	calls/p7_w4.ctat.tsv	P7	imatinib
```

Caller output in the `calls` column belongs to that row's sample. A file given with `--calls` is assigned by its own `sample` column when it has one (CTAT-LR-Fusion merged output, for example), and otherwise only adds fusions to look at. Calls that no split read supports are still listed for their sample, marked as such.

Check a sheet before a long run: `junctura sheet samples.tsv` lists the samples, groups, files and metadata, and reports every problem with its line number (a missing file or index, a repeated sample name, an unknown `control` value, a group that is a control on one line but not another).

## Large BAM files

BAM size does not matter much: only the partner regions are read, through the index, so a 200 GB BAM costs about as much as its reads in those genes.

- Pass 1 keeps only reads whose SA tag points to the other partner; pass 2 streams the regions and keeps counts. Memory stays small even for highly expressed genes.
- `--threads N` reads N samples in parallel.
- BAMs can stay where they are: give an https or s3 URL in the sheet and only the index and the needed blocks are downloaded. For s3 set the usual AWS variables; for private https storage use a signed URL.
- CRAM works with `--fasta` pointing to the reference it was made with.
- Unindexed or name-sorted BAMs are refused; run `samtools sort` and `samtools index` first.

## Output

```bash
junctura report --gtf genes.gtf --samples samples.tsv --fusion BCR::ABL1 \
    --ensembl --cytoband cytoBand.txt.gz -o report.json --html report.html
```

- `report.json` opens in any copy of the viewer (**Load caller output or report…**), or run `junctura view report.json`.
- `report.html` is the viewer with the report built in. Open it directly; it needs no server.

## What is computed

- **Reads.** A fusion read has one alignment in each partner, in the 5′→3′ order of the fusion. Reads in the other order are counted as reciprocal. The read junction is snapped to an annotated exon boundary within `--snap` nt (default 12). Unannotated junctions are kept when at least `--min-reads` reads share them (default 2).
- **Isoforms.** One isoform per distinct pair of junction positions. Names give the exon numbers of the canonical transcripts, with the offset when the junction is not at an exon boundary, for example `B14;A2(+3)`, and `n` when the junction is outside the canonical exons.
- **Exon models.** Two models are written, and the viewer switches between them:
  - *Canonical transcript*: the MANE Select or Ensembl canonical transcript of each gene.
  - *All isoforms, collapsed*: the exons of all transcripts of the chosen biotypes (`--collapse-biotypes`, default protein-coding and NMD), merged and split at every exon boundary and at every fusion junction. It works like a synthetic transcript that holds every isoform, so reads using exons outside the canonical transcript are drawn too.
- **Frame and protein.** From the CDS of the canonical transcripts: a junction is in frame when the coding bases contributed by the 5′ partner and the coding position in the 3′ partner have the same phase. With sequence, the fusion is translated to its stop codon.
- **Per sample.** Fusion reads per isoform, wild-type reads of each partner, and reads per exon.

## Limits

- Long reads with split alignments are supported. Short-read chimeric alignments (STAR `WithinBAM`, BWA) carry SA tags and may work but are untested. Discordant pairs are not used.
- The 3′ partner must be an annotated gene.
- Up to `--max-reads` reads per sample and fusion are stored for drawing (default 400); counts always use every read.

## A real test set

`tools/fetch_sgnex.sh <folder>` downloads the BCR and ABL1 regions of the public [SG-NEx](https://github.com/GoekeLab/sg-nex-data) Nanopore BAMs: 14 K562 runs (BCR::ABL1 positive) and 11 MCF7 runs (control), about 12 MB. It also downloads the Ensembl 110 annotation of the two genes and the UCSC cytobands, and writes `samples.tsv`. Keep the folder outside the repository.

```bash
tools/fetch_sgnex.sh ~/junctura-testdata/sgnex
cd ~/junctura-testdata/sgnex
junctura report --gtf annotation/bcr_abl1.gtf --samples samples.tsv \
    --fusion BCR::ABL1 --ensembl --cytoband annotation/cytoBand.hg38.txt.gz --cache .cache \
    --reference "GRCh38 · Ensembl 110" -o report.json --html report.html
```

Expected: about 50 BCR::ABL1 reads in 10 of the 14 K562 runs and none in MCF7. Most join BCR exon 14 to ABL1 exon 2 (e14a2, also called b3a2), in frame, giving the 2,031-residue p210 protein.

SG-NEx data: Chen, Y. et al. A systematic benchmark of Nanopore long-read RNA sequencing for transcript-level analysis in human cell lines. *Nature Methods* (2025). Check the SG-NEx terms before sharing figures made from it.
