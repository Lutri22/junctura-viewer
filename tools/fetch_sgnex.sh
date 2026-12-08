#!/usr/bin/env bash
# Download a small real test set for junctura-report: the BCR and ABL1 regions
# of the public SG-NEx Nanopore BAMs (K562, which carries BCR::ABL1, and MCF7
# as a control), the matching Ensembl annotation and the UCSC cytobands.
# Only the two gene regions are read from each BAM (about 12 MB in all).
#
#   tools/fetch_sgnex.sh ~/junctura-testdata/sgnex
#
# Needs samtools, python3 with pysam, and curl. The data are not part of this
# repository; keep them outside it. SG-NEx: Chen et al., Nature Methods 2025.
set -euo pipefail
OUT=${1:?give a folder to write to, outside the repository}
mkdir -p "$OUT/bam" "$OUT/annotation"
cd "$OUT"
S3=https://sg-nex-data.s3.amazonaws.com
BASE=$S3/data/sequencing_data_ont/bam/genome
REG="22:23160000-23340000 9:130690000-130910000"   # BCR and ABL1, GRCh38, with margins

for c in K562 MCF7; do
  curl -s "$S3/?list-type=2&prefix=data/sequencing_data_ont/bam/genome/SGNex_${c}_&delimiter=/" | grep -oE "SGNex_${c}_[^/<]+"
done | sort -u | grep -vi spike > runs.txt
echo "$(wc -l < runs.txt) runs"

cd bam
while read -r run; do
  [ -s "$run.bam" ] && continue
  samtools view -b -o "$run.tmp.bam" -X "$BASE/$run/$run.bam" "$BASE/$run/$run.bam.bai" $REG
  samtools sort -o "$run.bam" "$run.tmp.bam" && rm "$run.tmp.bam" && samtools index "$run.bam"
  echo "$run  $(samtools view -c "$run.bam") reads"
done < ../runs.txt
rm -f ./*.bam.bai.tmp* 2>/dev/null || true
cd ..

[ -s annotation/bcr_abl1.gtf ] || curl -s https://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/Homo_sapiens.GRCh38.110.gtf.gz \
  | gunzip -c | awk -F'\t' '$1=="22"||$1=="9"' | grep -E 'gene_name "(BCR|ABL1)";' > annotation/bcr_abl1.gtf
[ -s annotation/cytoBand.hg38.txt.gz ] || curl -s -o annotation/cytoBand.hg38.txt.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz

# sample sheet, with the mapped reads of each whole BAM (read from its index only)
python3 - "$BASE" <<'EOF'
import os, sys, tempfile, pysam
base = sys.argv[1]
runs = [l.strip() for l in open("runs.txt") if l.strip()]
here = os.getcwd(); os.chdir(tempfile.mkdtemp())
rows = []
for run in runs:
    url = f"{base}/{run}/{run}.bam"
    with pysam.AlignmentFile(url, index_filename=url + ".bai") as b:
        m = b.mapped
    _, cell, proto, rep, r = run.split("_")
    pos = cell == "K562"
    rows.append([f"{cell}_{proto}_{rep.replace('replicate', 'r')}_{r}", cell, f"bam/{run}.bam", f"{m / 1e6:.3f}", "no" if pos else "yes",
                 "CML cell line, BCR::ABL1 positive" if pos else "breast cancer cell line, no BCR::ABL1"])
os.chdir(here)
with open("samples.tsv", "w") as fh:
    fh.write("sample\tgroup\tbam\tmapped_millions\tcontrol\tgroup_description\n")
    fh.writelines("\t".join(r) + "\n" for r in rows)
print(f"samples.tsv: {len(rows)} samples")
EOF
