Role: senior biostatistician + AMR genomics reviewer (pre-registration, non-inferiority designs). Be blunt; cite only checkable work.

Round 28. The locked PLAN v7.0 leave-one-cluster-out (LOCO) run is finished. You approved r6 in round 7 (VERDICT: OK). We locked it and ran it. We are not asking you to redesign the locked analysis. We are asking what to do next.

Hard constraints, already fixed:
- Plan §9: after seeing results, no change of thresholds, margins, drugs, clusters, weights or metrics. After any cluster prediction exists, only bug fixes, and both versions are reported.
- Stop rule S2: G' < 6 means no formal test of claim A or B. Descriptive tables only. The claims are not made.
- The user wants novelty and positive results, and earlier said to stay with the Neon plan (not switch to other research directions). Positive results cannot be manufactured. No tuning on held-out clusters. No clinical-validation claim. Associations, not causes.
- No new outside data without the user's OK. Do not read clade_k, T-prime or sealed outer labels.

Result (pre-registered internal development result, not confirmatory):
- Eligibility saved 14:06:58 IST, before any LOCO model. G' = 5 clusters eligible on all 5 primary vectors: 8, 10, 11, 12, 15. Floor is 6. So no p-value, CI or Holm. Claims A and B are NOT TESTED (neither passed nor failed).
- Amikacin 16 is the limiting vector: 5 of 9 clusters eligible. Eligible clusters per vector: gentamicin 4: 8; gentamicin 8: 8; tobramycin 4: 7; tobramycin 8: 7; amikacin 16: 5. Cluster 6 fails all 5. Clusters 13 and 14 fail amikacin 16 (6 and 7 positives). Cluster 7 has 9 amikacin positives and only 5 tobramycin negatives.
- Descriptive primary-set means, equal cluster weights, positive favours M1:
  dAUROC M1-a1 +0.0127 (SD 0.0285)
  dBSS M1-a1 -0.0644 (SD 0.2059)
  dBSS M1-b -0.0600 (SD 0.1857)
  Genome-weighted: +0.0148, -0.1033, -0.1054
- Per cluster dAUROC / dBSS(a1) / dBSS(b):
  8: -0.0079 / +0.0901 / +0.0100
  10: +0.0227 / +0.0366 / +0.0196
  11: -0.0088 / -0.0015 / +0.0445
  12: +0.0584 / -0.4246 / -0.3915
  15: -0.0009 / -0.0226 / +0.0173
- No primary cluster has dAUROC <= -0.02. Cluster 12 has dBSS <= -0.03 vs a1 and <= 0 vs b.
- Cluster 12, amikacin t=16: held-out prevalence 400/459 = 87%, training prevalence 9.8%. M1 Brier 0.272, a1 0.168, (b) 0.187. BS_ref from training prevalence is 0.088, so dBSS = -1.185. Cluster 12 alone pulls both dBSS means negative.
- Tobramycin: M1 Brier worse than a1 in all 7 tobramycin-eligible clusters (drug-level mean -0.1021). Gentamicin: M1 better on average (+0.0247 over 8 clusters).
- Exploratory drug-level: gentamicin dAUROC -0.0085, dBSS vs a1 +0.0247, vs b +0.0285 (8 clusters). Tobramycin +0.0282 / -0.1021 / -0.0492 (7). Amikacin +0.0137 / -0.1193 / -0.1377 (5).
- Secondaries: M1-cal (isotonic) dBSS vs a1 -0.1708. M1-lin -0.1363. Held-out interval log-likelihood M1 minus intercept-only null: gentamicin +0.560, tobramycin +0.281, amikacin +0.470 nats per genome.
- Dev §7 passed its gate, but M1's Brier was already worse than a1's on 4 of 5 vectors there.
- Cluster-level dBSS SD is about 0.19 to 0.21, far above the §6 power assumption of 0.02 to 0.05.
- Not run: committee (a), reference (c), M1-E, amikacin audit bound items 3-5, SLV-12 and Yu-clade partitions (Yu-clade needs clade_k), platform and ST tables, sign-flip randomisation.
- Locked plan sha256 unchanged. Deviations D1 (dev id mismatch), D2 (§7 implementation), D3 (LOCO implementation, before results), D4 (exploratory pooled AUROC bug fix; primary-set numbers unaffected).

Please answer:
1. In plain words, what does this result mean for the two claims and for novelty?
2. What should we do next, and in what order? Separate (a) steps that stay inside the locked plan, (b) steps that would be a new pre-registration, and (c) steps that would break §9.
3. Are any of the unrun pre-specified secondaries worth running, or would they only add description?
4. Is there an honest way to get novelty or a positive result from here, without changing the locked rules after seeing them? If not, say so.
5. Flag anything above you think we are misreading.

End with VERDICT: NEXT + a numbered recommendation.
