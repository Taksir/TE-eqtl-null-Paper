#!/usr/bin/env bash
# Stage 1, step 1: Geuvadis (E-GEUV-1) expression matrices, sample table, READMEs.
source "$(dirname "$0")/lib.sh"
B=https://ftp.ebi.ac.uk/pub/databases/microarray/data/experiment/GEUV/E-GEUV-1
D=$ROOT/data/raw/geuvadis
fetch $B/E-GEUV-1.sdrf.txt $D/E-GEUV-1.sdrf.txt "sample table"
fetch $B/E-GEUV-1.idf.txt $D/E-GEUV-1.idf.txt "experiment description"
fetch $B/analysis_results/README $D/README "file descriptions"
fetch $B/analysis_results/GeuvadisRNASeqAnalysisFiles_README.txt $D/GeuvadisRNASeqAnalysisFiles_README.txt "file descriptions"
fetch $B/analysis_results/GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz $D/GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz "PEER-normalised gene matrix (462)"
fetch $B/analysis_results/GD660.GeneQuantRPKM.txt.gz $D/GD660.GeneQuantRPKM.txt.gz "raw gene RPKM (660 runs)"
fetch $B/analysis_results/GD660.GeneQuantCount.txt.gz $D/GD660.GeneQuantCount.txt.gz "raw gene counts (660 runs)"
fetch $B/analysis_results/GD462.RepeatQuantCount.45N.50FRF.samplename.resk0.txt.gz $D/GD462.RepeatQuantCount.45N.50FRF.samplename.resk0.txt.gz "repeat quantification (462); reference for cross-mapping check"
