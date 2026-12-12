## Deviations, limits and things not verified

- Matched SNPs for the high-quality subset: each set draws a random 10% of the eligible pool (HWE and tagging filters applied first), not of the whole pool; the quality filters for matched SNPs use HWE exact p computed here on the pool SNPs (same Wigginton function as stage 1) in the populations of the arm.
- Hits per scan for the split (T2) are taken from the exact float64 candidate list of the scan; per-scan files store BH hit pairs only if there are fewer than 200,000 BH hits; counts by class are always stored.
- Region exclusion: genes are dropped when their interval overlaps a region; loci and matched SNPs when their position lies inside. The BH family of these runs is the family of the remaining pairs.
- The empirical family-wise threshold uses the permutations of the main variant only (200 in EUR, 100 otherwise); with 100 permutations the 5% point rests on the 5 smallest minima.
- Not verified: whether best r2 within 50 kb of a thin 15% pool reflects tagging by the full panel; the Buja-Eyuboglu variant of Zhou et al. 2022 beyond the form implemented here; interaction of the region exclusion with the gene sets of R6b.
