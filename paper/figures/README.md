# Figures

All figures are written by `scripts/70_paper_figures.py` (run `python3 -I scripts/70_paper_figures.py`) as PDF and PNG (300 dpi). The script reads only files under `results/`; no data values are typed in. Series: black circle = observed; blue square with thick bar = permutations (median, 2.5-97.5% interval); orange open triangle with dashed bar = matched SNPs. Hits are counted at BH q < 0.05. Symlog axes are linear between 0 and 1.

## fig1_ladder (panels A EUR, B ALL, C YRI)
- Source: `results/stage2/ladder_table.tsv`, rows family = all_trans, threshold = bh.
- Columns: arm, rung, observed, perm_median, perm_q025, perm_q975, matched_median, matched_q025, matched_q975.
- Omission: YRI has no R2 rung in the source (marked "not run").

## fig2_null_structure (EUR)
- A: `results/stage2b/perm_error_rates.tsv`, arm = EUR. Bars: 1 - share_ge1_bh (error bars 1 - share_ge1_bh_ci_hi / ci_lo) and share_ge1_bonf (error bars share_ge1_bonf_ci_lo / ci_hi). Intervals are those stored in the file.
- B: `results/stage2b/per_scan_stage2b.tsv.gz`, arm = EUR, variant = main, rungs R0, R2, R5; column all_hits_bh, kind = perm (ECDF, x axis log1p) and kind = observed (vertical line with marker).
- C: same file, column all_maxlocus_bh, kind = perm, rungs R0 and R5 (ECDF, log1p axis).
- No clipping.

## fig4_model (Figure 4)
- A: `results/stage3b/comparison_v2.tsv`; x = perm_mean, y = v1_mean (open grey) and v2_mean (filled black); all arms, rungs and thresholds (BH0.05, bonferroni, 1e-06, 1e-08); marker by arm. Cells with a zero on either axis would be omitted; the list is in `fig4_omitted_cells.txt` (none omitted). Factor-2 band is y = x/2 to 2x.
- B: `results/stage3b/decomposition.tsv`, threshold = 1e-08, arms EUR and ALL. Stacked components: nominal_Np, central_minus_Np (shown as "within-population variance term"), shift_excess, heavy_excess; the four sum to pred_mean. Negative components are clipped at 0 (so the stack height can differ slightly from pred_mean); the clipped values are listed in `fig4_omitted_cells.txt`. Stacking on a symlog axis: segment heights are not proportional to values.

## fig3_quality (Figure 3, EUR)
- A, B: `results/stage2b/locus_quality.tsv`, arm = EUR, group = TE and group = matched (all matched sets pooled); columns obs_exp_het and best_r2_50kb. Histograms are normalised to share of loci per bin. Values of obs_exp_het above 2 are clipped into the last bin (range 0-2).
- C: `results/stage2b/ladder_highquality.tsv`, arm = EUR, hit_class = all, threshold = bh; columns observed, perm_median/q025/q975, matched_median/q025/q975.

## figS1_qq
- Source: `results/stage2/pvalue_hist_EUR.npz`. Keys observed__main__R* and perm__main__R* (replicate row 0 only). The stored arrays are cumulative counts N(p <= 10^g) on grid_log10p (step 0.25 near 0, coarser in the tail). Expected -log10 p = -log10(count / count at p <= 1); observed = -grid_log10p. Only grid points with a nonzero count are plotted, so tail points are spaced by the grid.

## figS2_split
- Source: `results/stage2b/ladder_split.tsv`, threshold = bh, hit_class = inter_chromosomal and same_chromosome_gt1Mb, arms EUR and ALL; columns as in fig1.
