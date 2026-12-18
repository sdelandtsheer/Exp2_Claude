#!/bin/bash
# Fetch the additional public inputs of the agent analyses (sections 4.6, 5A.4, 5C) once each from their
# official addresses and record address, size and SHA-256. Small files first so later stages can start early.
cd /home/claude/exp2_claude/cache_ext
U=https://hgdownload.soe.ucsc.edu
G=https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists
get(){ # name url
  if [ ! -s "$1" ]; then curl -sS --fail --retry 3 --retry-delay 5 -o "$1.part" "$2" && mv "$1.part" "$1"; fi
  if [ -s "$1" ]; then printf "%s\t%s\t%s\t%s\t%s\n" "$1" "$2" "$(stat -c %s "$1")" "$(sha256sum "$1" | cut -d' ' -f1)" "$(date -u +%FT%TZ)" >> ledger.tsv; else printf "%s\t%s\tFAILED\t\t%s\n" "$1" "$2" "$(date -u +%FT%TZ)" >> ledger.tsv; fi
}
get hg38-blacklist.v2.bed.gz $G/hg38-blacklist.v2.bed.gz
get mm10-blacklist.v2.bed.gz $G/mm10-blacklist.v2.bed.gz
get mm9ToMm10.over.chain.gz $U/goldenPath/mm9/liftOver/mm9ToMm10.over.chain.gz
get hg38ToMm10.over.chain.gz $U/goldenPath/hg38/liftOver/hg38ToMm10.over.chain.gz
get mm10ToHg38.over.chain.gz $U/goldenPath/mm10/liftOver/mm10ToHg38.over.chain.gz
get hg38ToCalJac4.over.chain.gz $U/goldenPath/hg38/liftOver/hg38ToCalJac4.over.chain.gz
get hg38ToCanFam3.over.chain.gz $U/goldenPath/hg38/liftOver/hg38ToCanFam3.over.chain.gz
get mm10ToCanFam3.over.chain.gz $U/goldenPath/mm10/liftOver/mm10ToCanFam3.over.chain.gz
get mm10ToSpeTri2.over.chain.gz $U/goldenPath/mm10/liftOver/mm10ToSpeTri2.over.chain.gz
get hg38.2bit $U/goldenPath/hg38/bigZips/hg38.2bit
get mm10.2bit $U/goldenPath/mm10/bigZips/mm10.2bit
get hg38.k50.Umap.MultiTrackMappability.bw $U/gbdb/hg38/hoffmanMappability/k50.Umap.MultiTrackMappability.bw
get mm10.k50.Umap.MultiTrackMappability.bw $U/gbdb/mm10/hoffmanMappability/k50.Umap.MultiTrackMappability.bw
echo DONE >> ledger.tsv
