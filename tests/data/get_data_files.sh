#!/usr/bin/env bash
# Put the data files cool-seq-tool reads, as the database recording was made with,
# in the given directory, and check them against data_files.sha256.
# Usage: tests/data/get_data_files.sh DIRECTORY
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$1"
cd "$1"
get() {
  [ -f "$2" ] && return
  curl -fsSL --retry 10 --retry-delay 15 --retry-all-errors -o "$2.gz.part" "$1"
  gunzip -c "$2.gz.part" > "$2.part"
  mv "$2.part" "$2"
  rm "$2.gz.part"
}
mane=https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5
ucsc=https://hgdownload.soe.ucsc.edu/goldenPath
get "$mane/MANE.GRCh38.v1.5.summary.txt.gz" ncbi_mane_summary_1.5.txt
get "$mane/MANE.GRCh38.v1.5.refseq_genomic.gff.gz" ncbi_mane_refseq_genomic_1.5.gff
get "$ucsc/hg19/liftOver/hg19ToHg38.over.chain.gz" hg19ToHg38.over.chain
get "$ucsc/hg38/liftOver/hg38ToHg19.over.chain.gz" hg38ToHg19.over.chain
gunzip -c "$here/ncbi_lrg_refseqgene_20261219.tsv.gz" > ncbi_lrg_refseqgene_20261219.tsv
sha256sum --check "$here/data_files.sha256"
