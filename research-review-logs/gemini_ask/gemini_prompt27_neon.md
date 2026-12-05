Role: senior biostatistician + AMR genomics reviewer (pre-registration, non-inferiority designs). Be blunt; cite only checkable work.

Round 7 on PLAN v7 r6 (internal development study, not locked). My PI asked for this extra round. Your round 6 said: "Once fixes 1-2 are committed, lock r5 and run, no Round 7 needed." r6 commits both.

FIX 1, (b) tail family. M1's grid is normal or logistic only; extreme is not in it (§4). r5 already set F = the family M1 selected in that fold and drug; logistic s_b = sigma_b x sqrt(3)/pi. New synthetic zero-censoring test, logistic truth: matched gap to oracle Brier +0.00003 to +0.00006 at 4 cut-offs; without moment matching +0.0076 to +0.0106. Normal truth: +0.00006 to +0.00010. Caveat: (b) is fit by OLS on the reported dilution, whose mean is latent + ~0.5; that is why the 0.5 offset aligns.

FIX 2, Holm inside "robust". r6 freezes your reading (i): "robust" needs the corrected-t sensitivity to pass its own independently re-run Holm step-down, AND the genome-weighted jackknife-t to pass its own independently re-run Holm step-down. Sensitivities do not inherit the primary test's realised threshold. Label only; the primary Holm decision is unchanged.

Your editorial items: (1) sign-flip flips margin-shifted cluster differences; G'=6 floor 2^-6 = 0.015625 stated as uninformative for Holm step 1. (2) Genome-weighted weights: the stated Kish 5.26 equals (sum n_g)^2 / sum n_g^2 on the 9 total genome counts (checked), so it uses total cluster size; the text does not say so in words, nor what happens if a cluster has no MIC for one drug. (3) Off-grid Etest values: rounded up to the next doubling dilution and flagged. (4) (b) averages yhat_b over 5 seeds before the CDF.

Stale text in r6: the title line still says "DRAFT r5"; the r4-to-r5 changelog table still shows r5's old "at the Holm threshold the claim passed" wording for "robust".

Please: (a) confirm fixes 1-2 are committed correctly; (b) separate any remaining BLOCKING flaw from EDITORIAL ones; (c) say plainly whether r6 is lockable; (d) flag any claim of mine you think is wrong. Do not restate known limits (low power, fragile Brier leg). No new facts without a checkable source.
End with VERDICT: OK or VERDICT: REVISE + numbered fixes.
