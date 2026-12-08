# Reports from real reads

Caller output alone gives the junction and its support. For the other views (isoforms, reads, exon expression, protein and junction sequence) Junctura Viewer needs the reads and a gene annotation. The `junctura` command reads these and writes a report that the viewer opens.

## Install

Python 3.9 or later on Linux or macOS. pysam is easiest from bioconda, then the package from this repository:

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
| Samples | `--samples` | TSV with the columns `sample`, `group`, `bam`, and optionally `mapped_millions`, `control` (yes/no) and `description`. |
| Alignments | in the sample sheet | Coordinate-sorted and indexed BAM with split alignments carrying SA tags, as written by minimap2. Only the partner regions are read, so sliced BAMs work. |
| Fusions | `--fusion BCR::ABL1` or `--calls file` | 5′ partner first. `--calls` takes the gene pairs from CTAT-LR-Fusion, STAR-Fusion, JAFFA/JAFFAL or Arriba output. |
| Sequence and domains | `--ensembl` or `--fasta genome.fa` | Optional. Adds the junction sequence, the translated protein, and Pfam domains (Ensembl only). `--ensembl` sends gene region coordinates and protein IDs to rest.ensembl.org; nothing else leaves the computer. |
| Chromosome bands | `--cytoband cytoBand.txt.gz` | Optional, from UCSC. |

`mapped_millions` is the number of mapped reads in the whole BAM, used for reads per million. Give it when the BAMs are sliced; otherwise it is read from each BAM index.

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
