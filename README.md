<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/Lutri22/junctura-viewer/main/assets/logo-dark.svg">
    <img src="https://raw.githubusercontent.com/Lutri22/junctura-viewer/main/assets/logo.svg" alt="Junctura Viewer" width="390">
  </picture>
</p>

<p align="center"><b>Gene fusions, drawn so they explain themselves.</b><br>
An interactive viewer for fusion transcripts, built for long-read RNA sequencing.</p>

<p align="center">
  <a href="https://github.com/Lutri22/junctura-viewer/actions/workflows/ci.yml"><img alt="Tests" src="https://github.com/Lutri22/junctura-viewer/actions/workflows/ci.yml/badge.svg"></a>
  <a href="https://pypi.org/project/junctura-viewer/"><img alt="PyPI" src="https://img.shields.io/pypi/v/junctura-viewer?color=555555"></a>
  <a href="https://github.com/Lutri22/junctura-viewer/blob/main/LICENSE"><img alt="MIT licence" src="https://img.shields.io/badge/licence-MIT-555555"></a>
</p>

![Junctura Viewer showing an EML4::ALK fusion as a metro map](https://raw.githubusercontent.com/Lutri22/junctura-viewer/main/docs/screenshot.png)

> **Status: early release (0.1).** The viewer opens caller output directly in the browser, and the `junctura` command turns indexed BAM files and a GTF into a report with the real reads. Formats and options may still change; see the [changelog](CHANGELOG.md) and the [roadmap](#roadmap).

## Why

Most fusion visualisations show where two genes break and stop there. Junctura Viewer shows what the fusion *is*: which exons are joined, which isoforms the long reads actually saw, whether the reading frame survives, which protein domains are kept or lost, and how all of this changes between samples.

## What it shows

- **Metro map of the fusion transcript.** Exons are stations, sized and spaced by exon and intron length, and each isoform is a line as thick as its read count. Skipped exons are hops and stop codons are bars. A **sashimi** view with coverage, junction arcs and exon models drawn to scale is one click away.
- **Reads.** Every long read as one row, grouped by isoform, so isoforms are observed rather than inferred.
- **Protein.** Wild-type partners and the fusion protein aligned, with domains kept or lost and the frame at the junction.
- **Genome.** The rearrangement behind the fusion, animated for inversions and drawn for translocations.
- **Junction sequence.** Codons and translation across the junction, with frame phase and frameshifts made visible.
- **Exon-level expression.** The 5′/3′ imbalance of each partner as independent evidence.
- **Evidence and artefact filters.** Junction consistency, anchor lengths, read-through and template-switching checks, and absence from controls.
- **Samples.** Fusion abundance by group (for example control, tumour, treated), and any two samples side by side with a table of differences.
- **Novel fusions.** Junctions inside exons and partners with no annotated gene, drawn from read-derived exons.
- **Zoom and full screen.** Zoom into any figure, drag to pan, or give it the whole screen; it stays interactive.
- **Publication export.** SVG and high-resolution PNG of each figure, always on a white background.

| Sashimi view | Two samples side by side |
| --- | --- |
| ![Sashimi plot with exon models](https://raw.githubusercontent.com/Lutri22/junctura-viewer/main/docs/sashimi.png) | ![Tumour and treated samples compared](https://raw.githubusercontent.com/Lutri22/junctura-viewer/main/docs/side-by-side.png) |

## Install and use

There are two parts, and you may need only the first.

**The viewer** is one HTML file with no dependencies, no build step and nothing to install.

1. Download `junctura-viewer.html` from the [latest release](https://github.com/Lutri22/junctura-viewer/releases/latest), or use [`app/index.html`](app/index.html) from a clone of this repository.
2. Open it in a recent browser (Chrome, Edge, Firefox or Safari).
3. Explore the simulated demo, or choose **Load caller output or report…** and pick one of the files in [`examples/`](examples/) or your own.

From caller output alone you see the junctions, their support and the call list. Your files are read by the browser on your computer. Nothing is uploaded, and the page loads nothing from other sites.

**The `junctura` command** builds the full picture from your reads: isoforms, reads, frame, protein and per-sample counts. It runs on Linux and macOS (on Windows, through WSL) with Python 3.10 or later:

```sh
pip install junctura-viewer
```

It uses [pysam](https://github.com/pysam-developers/pysam), which pip installs for you; if that fails on your system, install pysam from bioconda first. Then:

```sh
junctura sheet samples.tsv                     # check the sample sheet
junctura report --samples samples.tsv --gtf genes.gtf.gz \
    --fusion BCR::ABL1 -o report.json --html report.html
junctura view report.json --open               # or open report.html
```

The command reads indexed BAM or CRAM files, local or remote, and only the regions of the fusion partners. The report opens in the viewer (**Load caller output or report…**), or as `report.html`, a copy of the viewer with the report built in that you can share as a single file. Reads can be drawn on the fusion transcript or on the genome, against the canonical transcripts or a collapsed model of all isoforms. See [docs/real-data.md](docs/real-data.md) for every option and a small public test set (SG-NEx K562 and MCF7, BCR::ABL1).

## Supported caller output

| Caller | File | What is read |
| --- | --- | --- |
| [CTAT-LR-Fusion](https://github.com/TrinityCTAT/CTAT-LR-fusion) | `ctat-LR-fusion.fusion_predictions.tsv` | fusion name, breakpoints, long-read support, splice type |
| [STAR-Fusion](https://github.com/STAR-Fusion/STAR-Fusion) | `star-fusion.fusion_predictions.tsv` | fusion name, breakpoints, junction and spanning reads |
| [JAFFA / JAFFAL](https://github.com/Oshlack/JAFFA) | `jaffa_results.csv` | genes, breakpoints, spanning reads, frame, classification |
| [Arriba](https://github.com/suhrig/arriba) | `fusions.tsv` | genes, breakpoints, split reads and discordant mates, frame, confidence |

The format is detected from the header. Details are in [docs/input-formats.md](docs/input-formats.md). From caller output alone Junctura Viewer shows the junction, its support and a call list; exon, isoform, read and protein views need the reads and an annotation (see [docs/real-data.md](docs/real-data.md)).

## Roadmap

- [x] Interactive views on simulated long-read data: metro map, sashimi, reads, protein, genome, junction sequence
- [x] Multiple samples and side-by-side comparison
- [x] Reading CTAT-LR-Fusion, STAR-Fusion, JAFFAL and Arriba output
- [x] SVG and PNG export
- [x] A command-line report generator from BAM and GTF, with a sample sheet
- [x] Frame, protein and Pfam domains from the annotation
- [x] Reads on the genome, and a collapsed exon model of all isoforms
- [ ] Load reads (BAM with index) and a gene annotation (GTF) in the browser
- [ ] Isoform discovery from reads, including novel exons
- [ ] Consensus across callers
- [ ] A Nextflow module for the report generator

## Contributing

Ideas, bug reports and pull requests are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md).

## Licence and disclaimer

Junctura Viewer is released under the [MIT licence](LICENSE). It is research software provided as is, without warranty of any kind. It is not a medical device and must not be used for diagnosis or treatment decisions.

Gene, transcript and protein identifiers belong to their respective databases (HGNC, RefSeq, UniProt). Caller names refer to the independent projects linked above; Junctura Viewer is not affiliated with them.
