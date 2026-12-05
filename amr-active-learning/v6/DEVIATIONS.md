# v6.0 deviations and operational definitions

These are logged departures or operationalisations of PLAN_v6.0. They are not edits to the locked plan text. Status of all v6.0 source-LOCO work is a pre-registered internal development study (§0). Sealed outer labels were not opened.

## D-v6-1. AMRFinderPlus exit status (operational definition)

PLAN_v6.0 §3.1 requires that a genome's `amrfinder` log "shows exit status 0". `v51/fetch_annotate.sh` was not edited. It writes the final TSV only when `amrfinder` returns success, and the captured log then contains the line `amrfinder took <n> seconds to complete`. It does not write a numeric `exit 0`.

Validity therefore treats the log as exit 0 if it contains that completion line, or an explicit `exit=0` line. The one-time retry (`lgal/run_retry_annotate.py`), which runs only after `fetch_annotate.sh` finishes, appends `exit=<code>` to the log.

## D-v6-2. E. coli timing used an empty AMRFinderPlus block

The §10 item 3 shakedown is 1 E. coli clade × 1 seed, all 7 v6.0 arms, with per-round weighted χ² refit. The box has no complete E. coli AMRFinderPlus annotation set, and the plan forbids reading Kp or Sa labels for this run. The timing run therefore used an empty AMR feature block and set every catalogue state to U?. It is a runtime shakedown only, not a Kp/Sa or catalogue result. Measured wall time and RSS are in `v6/timing_ecoli.json`.

## D-v6-3. B0 AULC is undefined in the timing output

B0 is round 0 only, so it has a single budget point. The trapezoid AULC is undefined and is reported as NaN. The nAUPRC at B = 0 is still computed inside the loop.

No other deviations were logged before lock. If the post-annotation retry, dry-run, missingness check, lock, or screen records a further departure, it will be appended here before or with the lock commit.
