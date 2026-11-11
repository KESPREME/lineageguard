# Study C addendum, ethambutol, draft

Status: DRAFT. This is not a registration and not a confirmatory result. Tag `freeze-studyC-rc2` marks this draft. Rifampicin and isoniazid Studies A, B, and C stay nulls. No sealed file is opened by this addendum.

## What the dev screen passed

Ethambutol is the only other drug that passed both the ceiling gate and a headroom gate. On nine dev pseudo-targets, with delta 0.005:

- median ceiling gain 0.008505028012060219
- median attenuation-oracle H 0.005042143946047489
- median SSX-oracle gain 0.00978840523617766

The counts, the ECOFF 4.0 mg/L, and the WHO Group 1 and Group 2 protection rule are those in `outputs/stage6/inventory.json` and `config/stage6_screen.yaml`. An L1 pseudo-target stays non-confirmatory and was included in the median.

Ethionamide passed the SSX headroom gate and failed the ceiling gate. Moxifloxacin passed the ceiling gate and failed both headroom gates. Neither is carried. Holm is not applied, because only one drug was carried.

## What the realised editor did

The editor was this Grok 4.7 session, in the SSX action space, on the three fold_L4 pseudo-targets only. Prompts were committed in `a955fb5b6259fbd663dd5c8225727fa498a4733a` before the edits. The training cut-off is UNVERIFIED.

The median gain versus identity is -0.002641628201192292. The median gain versus E3 is -0.010299008495186196. No protected coefficient changed. The sign rule held. Sensitivity on the non-confirmatory L1 target, and specificity on L3, missed the pre-stated margins of 0.02 and 0.01.

The dev oracle had headroom. The realised edits did not take it. This draft does not lock an editor that beat identity, and it does not open a confirmatory arm.

## What would have to be true before a confirmatory ethambutol analysis

A later protocol would have to pre-specify the editor before seeing the sealed fold, keep Group 1 and Group 2 rows protected, and state a delta of max(0.005, 5% of the source Brier). That protocol is not written here. The numbers above are dev numbers.
