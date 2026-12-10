#!/usr/bin/env bash
# Stage 1, step 2: 1000G phase 3 MEI/SV VCF, sample panel, relatedness, ped; UCSC rmsk.
source "$(dirname "$0")/lib.sh"
S=https://1000genomes.s3.amazonaws.com
D=$ROOT/data/raw/1000g
fetch $S/phase3/integrated_sv_map/ALL.wgs.integrated_sv_map_v2.20130502.svs.genotypes.vcf.gz $D/svs.genotypes.vcf.gz "phase 3 SV/MEI genotypes"
fetch $S/release/20130502/integrated_call_samples_v3.20130502.ALL.panel $D/integrated_call_samples_v3.20130502.ALL.panel "sample panel (pop, sex)"
fetch $S/release/20130502/20140625_related_individuals.txt $D/20140625_related_individuals.txt "relatedness list" || echo "RELATEDNESS FILE NOT REACHABLE" >&2
fetch https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/rmsk.txt.gz $ROOT/data/raw/ucsc/rmsk.txt.gz "hg19 RepeatMasker (stage 4a)"
