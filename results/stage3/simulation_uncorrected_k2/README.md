# Superseded simulation run (kept for the record)

`old_sim_clean.tsv` is the "clean" scenario of `scripts/30_simulate_nullmodel.py` run with the first
version of `nullmodel.mehler_var`, which used the Gaussian-copula k = 2 term without the Haar
correction (derivation, Lemma "haar"). It is the evidence for the statement in the derivation that the
uncorrected variance was too high. Compare rows `model_free` and `perm_empirical`, threshold `1e-4`
(pred_sd) and the lambda_gc_q025 / lambda_gc_q975 columns. Not used for any other result.
