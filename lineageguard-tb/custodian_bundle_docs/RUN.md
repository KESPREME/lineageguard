# Custodian bundle

Code tag: `reseal-v2-verified`
Commit: `d00cd8ef293acb5c42c1a79149d9c690000d8488`
Tag object: `b3136bebb4bc40427571a83278d6dd1a5b59832a`

This is not Freeze 1 and not Freeze 2. The bundle was not executed here. It does not contain `seal.key`, the old `.lgseal` files, or plaintext labels.

## Environment

- Python 3.12.3
- age 1.1.1
- `requirements.lock` (also copied beside this file): numpy 2.5.4, pandas 3.1.1, pyarrow 26.0.1, scikit-learn 1.9.1, scipy 1.18.1, PyYAML 6.0.1, cryptography 41.0.7, pytest 9.2.0, tokenizers 0.23.3

Install from the unpacked tree:

```bash
python3 -m pip install -r requirements.lock
```

## Command

The age identity stays outside the tree. `study_a_predictions.json` is not in this bundle: outer predictions were not computed. The script exits before decrypt if that file is missing, if it sits inside the tree, or if the commit does not match.

`p_reference` is D* (E3). `p_candidate` is L. Thresholds are the source-locked operating thresholds. Each row's `id` must match the sealed `UNIQUEID`. The output JSON has theta, the 90% interval used for TOST, and the safety co-primaries. It does not write per-isolate rows.

```bash
tar -xzf lineageguard-reseal-v2-verified.tar.gz
printf '%s\n' 'd00cd8ef293acb5c42c1a79149d9c690000d8488' > BUNDLE_COMMIT.txt
export LINEAGEGUARD_AGE_IDENTITY=/secure/custodian_identity.txt
python3 scripts/custodian_outer.py \
  --identity "$LINEAGEGUARD_AGE_IDENTITY" \
  --registered-commit d00cd8ef293acb5c42c1a79149d9c690000d8488 \
  --predictions /secure/study_a_predictions.json \
  --output /secure/study_a_aggregate.json
```

Family A stays `hypothesis_tested: false` because `outputs/stage3/veto.json` records insufficient headroom. The numbers the script would write are descriptive.

The eight `.age2` files are inside the archive at `data/sealed/fold_L*/{INH,RIF}_labels.lgseal.age2` and are also copied under `age2/` with the fold name in the filename. Those two copies have the same sha256.

`inputs/` holds the non-label feature table, the fold commitment files, and the WHO token grades. Those files are gitignored, so they are not in the archive. No other fold has a feature table. The feature tables are catalogue rows, not per-isolate genotype matrices.

## sha256

| Bytes | sha256 | Path |
| --- | --- | --- |
| 359652 | `b155e927cd978c5380d1975c9efe71141ec081eb80403b3a42140ba85e9ea172` | `age2/fold_L1_INH_labels.lgseal.age2` |
| 353081 | `2d33d93efbab9efd4b741e3f14dc4de364a8fdea6ce4be6023611d08bff7904c` | `age2/fold_L1_RIF_labels.lgseal.age2` |
| 2586490 | `a7f6e385a68d4d757606d038d43901c40bb1fc0172ac580e2952fd1fd1d8010b` | `age2/fold_L2_INH_labels.lgseal.age2` |
| 2562518 | `f4b29c3dcdb46a001f38a5754147ff4a4d4095a1b292b047444c44c46a2d74ca` | `age2/fold_L2_RIF_labels.lgseal.age2` |
| 545645 | `7ef1822a793f6b39852d017da294e456252af282ff106aa5f1f090c500d903a7` | `age2/fold_L3_INH_labels.lgseal.age2` |
| 529519 | `1ff982b8eb03fd12da8e4e7b437f74b91109eabab1181ee38278ad0fcdecd7c2` | `age2/fold_L3_RIF_labels.lgseal.age2` |
| 3787028 | `1a53eafdab2361796849008092d7dade8d64e736e339f87ac8970d9af2549a78` | `age2/fold_L4_INH_labels.lgseal.age2` |
| 3627536 | `556b80d072e3e0c3e974493fdb5e288631e02b5814e16a4e3e45df87bd977af2` | `age2/fold_L4_RIF_labels.lgseal.age2` |
| 12451 | `12bf00f62c631d9188ed0b08ee07223cf461079ec5ffe7e164eaac1242faec75` | `inputs/features/fold_L4/INH/feature_table.parquet` |
| 14517 | `934bd5429d510cfa8a6c5dc070dbc39d859facccca66d8c0d67f036752064d8d` | `inputs/features/fold_L4/RIF/feature_table.parquet` |
| 403 | `0ee7c0d20442675a7260955623477b2d7fe064f06ac82a1db82f92ebad4dc0e4` | `inputs/folds/fold_L1/source/INH_commitment.json` |
| 403 | `54aecc0b76fccaf7ef5797b75ab13035a243b9df149c5e7da35d168c0f63fa0f` | `inputs/folds/fold_L1/source/RIF_commitment.json` |
| 403 | `3b80399bc63ee51a37da99b78cd1bfb2eb8e04fd5ea9f92ae2f3e1375220941c` | `inputs/folds/fold_L2/source/INH_commitment.json` |
| 403 | `c9e79a26a62a82c6c1666eed0992d4f54e2d19a561111e35ee29edfc9ebd608b` | `inputs/folds/fold_L2/source/RIF_commitment.json` |
| 403 | `28be94348d14b06d36b83052c751a94a90c6b7e55851dce031369c8648cacd4a` | `inputs/folds/fold_L3/source/INH_commitment.json` |
| 403 | `8fbbf0076da081ed6794a0cc691e38bc17191f214574a9b6044db6caf17eaacb` | `inputs/folds/fold_L3/source/RIF_commitment.json` |
| 403 | `56f80fb8e461b58df32001c06ecb87b353bd4069d0474e5535ba7a7e26f6877a` | `inputs/folds/fold_L4/source/INH_commitment.json` |
| 403 | `6195cf4dc51c0a0f92183c43c430ae35c7dc6072dbef2f76882b3d284c0dc9c0` | `inputs/folds/fold_L4/source/RIF_commitment.json` |
| 599203 | `77624a5489bbe0b3e65b695187d3739350c846c1918418c7024e556983fb4311` | `inputs/who_token_grades.json` |
| 15653904 | `3ca6b8a61b56848b961e23a87f2b72b47144683823561cd96e7bef446dfd414c` | `lineageguard-reseal-v2-verified.tar.gz` |
| 395 | `2f79c708abc0c499e1d517f633b38f3188f16b8fe8d96e6bd55d9d3c804bfe8c` | `requirements.lock` |
| 141 | `295b108ec2eb050aa3e8d903905a08a9cd62651df77efbe3792db69d188bdaef` | `requirements.txt` |
