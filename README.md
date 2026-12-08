<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/logo-dark.svg">
    <img src="assets/logo.svg" alt="Junctura Viewer" width="390">
  </picture>
</p>

<p align="center"><b>Gene fusions, drawn so they explain themselves.</b><br>
An interactive viewer for fusion transcripts, built for long-read RNA sequencing.</p>

<p align="center">
  <a href="LICENSE"><img alt="MIT licence" src="https://img.shields.io/badge/licence-MIT-555555"></a>
  <img alt="Status: pilot" src="https://img.shields.io/badge/status-pilot-555555">
</p>

![Junctura Viewer showing an EML4::ALK fusion as a metro map](docs/screenshot.png)

> **Status: pilot.** The viewer works end to end on built-in simulated data and reads the junction calls from common fusion callers. Loading real reads (BAM) and gene annotation (GTF) is the next milestone. See the [roadmap](#roadmap).

## Why

Most fusion visualisations show where two genes break and stop there. Junctura Viewer shows what the fusion *is*: which exons are joined, which isoforms the long reads actually saw, whether the reading frame survives, which protein domains are kept or lost, and how all of this changes between samples.

## What it shows

- **Metro map of the fusion transcript.** Exons are stations and each isoform is a line as thick as its read count. Skipped exons are hops and stop codons are bars. A **sashimi** view with coverage, junction arcs and exon models drawn to scale is one click away.
- **Reads.** Every long read as one row, grouped by isoform, so isoforms are observed rather than inferred.
- **Protein.** Wild-type partners and the fusion protein aligned, with domains kept or lost and the frame at the junction.
- **Genome.** The rearrangement behind the fusion, animated for inversions and drawn for translocations.
- **Junction sequence.** Codons and translation across the junction, with frame phase and frameshifts made visible.
- **Exon-level expression.** The 5′/3′ imbalance of each partner as independent evidence.
- **Evidence and artefact filters.** Junction consistency, anchor lengths, read-through and template-switching checks, and absence from controls.
- **Samples.** Fusion abundance by group (for example control, tumour, treated), and any two samples side by side with a table of differences.
- **Novel fusions.** Junctions inside exons and partners with no annotated gene, drawn from read-derived exons.
- **Publication export.** SVG and high-resolution PNG of each figure, always on a white background.

| Sashimi view | Two samples side by side |
| --- | --- |
| ![Sashimi plot with exon models](docs/sashimi.png) | ![Tumour and treated samples compared](docs/side-by-side.png) |

## Try it

Junctura Viewer is a single HTML file with no dependencies and no build step.

1. Download or clone this repository.
2. Open [`app/index.html`](app/index.html) in a recent browser (Chrome, Edge, Firefox or Safari).
3. Explore the simulated demo, or choose **Load caller output…** and pick one of the files in [`examples/`](examples/) or your own.

Your files are read by the browser on your computer. Nothing is uploaded, and the page loads nothing from other sites.

### With your own reads

The `junctura` command (`pip install` this repository; it needs [pysam](https://github.com/pysam-developers/pysam)) reads indexed BAM files, a GTF and the fusions to look at, and writes a report with the real reads, isoforms, frame, protein and per-sample counts. Open the report in the viewer, or open the HTML copy it writes. Reads can be drawn on the fusion transcript or on the genome, against the canonical transcripts or a collapsed model of all isoforms. See [docs/real-data.md](docs/real-data.md), which also has a small public test set (SG-NEx K562 and MCF7, BCR::ABL1).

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
