# Input formats

Junctura Viewer detects the format from the header line. Tab-separated and comma-separated files are both accepted; lines starting with `##` are skipped.

## CTAT-LR-Fusion and STAR-Fusion

Recognised by a `#FusionName` column.

| Field | Column |
| --- | --- |
| genes | `LeftGene`, `RightGene` (text after `^` is dropped), or `#FusionName` split at `--` |
| breakpoints | `LeftBreakpoint`, `RightBreakpoint` as `chr:position:strand` |
| supporting reads | `num_LR` (CTAT-LR-Fusion), or `JunctionReadCount` + `SpanningFragCount` (STAR-Fusion) |
| frame | `PROT_FUSION_TYPE`, if present (from FusionInspector annotation) |
| type | `SpliceType` |
| sample | `sample`, if present (add it when merging per-sample files) |

## JAFFA and JAFFAL

Recognised by a `fusion genes` column.

| Field | Column |
| --- | --- |
| genes | `fusion genes`, split at `:` |
| breakpoints | `chrom1`, `base1`, `strand1` and `chrom2`, `base2`, `strand2` |
| supporting reads | `spanning reads` + `spanning pairs` |
| frame | `inframe` |
| type | `classification` |
| sample | `sample` |

## Arriba

Recognised by `gene1` and `breakpoint1` columns.

| Field | Column |
| --- | --- |
| genes | `gene1`, `gene2` |
| breakpoints | `breakpoint1`, `breakpoint2` as `chr:position`; strand from `strand1(gene/fusion)` and `strand2(gene/fusion)` (the part after `/`) |
| supporting reads | `split_reads1` + `split_reads2` + `discordant_mates` |
| frame | `reading_frame` |
| type | `type` and `confidence` |

Calls are listed with the best supported first. If a file mixes several samples, choose the sample from the **Sample** list.
