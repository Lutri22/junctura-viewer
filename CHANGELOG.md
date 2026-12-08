# Changelog

All notable changes to Junctura Viewer are listed here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added

- A live demo on GitHub Pages: https://lutri22.github.io/junctura-viewer/

### Fixed

- Choosing a BAM, CRAM, compressed or very large file in the viewer gives a clear message instead of reading the whole file into the page.

## [0.1.0] - 2026-12-08

First public release.

### Added

- A single-file viewer with a built-in simulated demo: an EML4::ALK fusion with three isoforms and a novel KIF5B fusion to an unannotated region, across control, tumour and treated samples.
- Views: metro map and sashimi plot of the fusion transcript, read alignments, fusion protein with domains, genomic rearrangement, and junction sequence with translation.
- Exon-level expression, read QC, evidence and artefact filters, and clinical and functional context for each fusion.
- Sample comparison: abundance by group and any two samples side by side.
- Reading CTAT-LR-Fusion, STAR-Fusion, JAFFA/JAFFAL and Arriba output.
- SVG and PNG export of figures.
- The `junctura` Python package and command (`junctura report`, `junctura view`, `junctura calls`): reports from indexed BAM files and a GTF, with real reads, isoforms per junction, reading frame, protein, Pfam domains and per-sample counts; opened in the viewer or written as a self-contained HTML file.
- A sample sheet with custom sample names, groups, controls, per-sample caller output and any metadata columns; `junctura sheet` checks it.
- Large and remote BAM or CRAM files: only the partner regions are read, in two streaming passes, with `--threads` for parallel samples.
- Reads on the genome, at true scale or with introns shortened.
- A collapsed exon model of all isoforms, next to the canonical transcripts.
- A metro map to scale: station widths follow exon length and gaps intron length (square-root scale), with exact sizes on hover; the even layout stays one click away.
- Zoom (buttons, Ctrl + scroll or pinch), drag to pan and full screen for the main figure. The figure is redrawn at the new size, so text stays legible and every element stays clickable.
- `tools/fetch_sgnex.sh`: a small public test set (SG-NEx K562 and MCF7, BCR::ABL1).

### Fixed

- The junction marker of the metro map now sits on the junction curve of each isoform.
- Caller output with a sample column is matched to the sheet also when the caller added a read-file extension (JAFFAL reports `reads.fastq` for `reads.fastq.gz`); names that match no sample are reported.
- JAFFA output with `GENE1::GENE2` fusion names.

[Unreleased]: https://github.com/Lutri22/junctura-viewer/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/Lutri22/junctura-viewer/releases/tag/v0.1.0
