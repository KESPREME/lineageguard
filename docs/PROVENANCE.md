# Provenance

## Data sources actually used

| Source | Used for | Fetch from |
|---|---|---|
| CRyPTIC v3.4.1 tables (MUTATIONS, PREDICTIONS, phenotypes) | LineageGuard TB development and bridge truth | CRyPTIC data portal, https://crypticproject.info/datasets/ |
| WHO mutation catalogue, 2nd edition, and 3rd edition Web Annex C | Catalogue mapping and ethA grading check | WHO publications, https://www.who.int/publications |
| ENA read runs listed in `lineageguard-tb/studyH_targeted/production_A47/bridge2_manifest.csv` | Study H bridge genotyping | European Nucleotide Archive, by run accession |
| Yu et al. 2025 deposit, doi:10.17632/zs2mbjv7dn.3 (Mendeley) | AMR active learning, K. pneumoniae and S. aureus features and MIC data | Mendeley Data, https://data.mendeley.com/datasets/zs2mbjv7dn/3 |
| Yu et al. AMR_prediction GitHub repository | Split tables, E. coli data | The repository named in the Yu et al. paper |
| BV-BRC public genome API | Assemblies for AMRFinderPlus | https://www.bv-brc.org |
| AMRFinderPlus 4.2.7, database 2026-10-29.1 | Gene and mutation features | NCBI AMRFinderPlus |

None of these files is in the repository. The trading desk and its TRI validation notes are in [KESPREME/quantdesk](https://github.com/KESPREME/quantdesk).

## Locked plan hashes

Each hash was recomputed in this repository with `sha256sum` and matches the lock file.

| File | sha256 | Locked |
|---|---|---|
| `amr-active-learning/PLAN_v5.1.md` | `497dec2ca73d287cae868072d585460afdeca1d50dd4243df6aea6e3748cfa59` | 2026-11-26 02:31:47 IST |
| `amr-active-learning/PLAN_v6.0.md` | `d29adddce69acf11159903b3731abbcdfe1fd0434ade797deee95331d235aee8` | 2026-12-02 19:13:03 IST |
| `amr-active-learning/v7/PLAN_v7.0_DRAFT_r6_decisions.md` (PLAN v7.0) | `dadd26ef7739ed0c1d9d0f25ecace786908881b3f6810699c153bce6d18213be` | 2026-12-03 10:40:11 IST |
| `amr-active-learning/v7/cluster_list_fastbaps_2259.tsv` | `893a239b9b8cb659f811899f87298aee10ca9f218644df6694cb76f760b2ccf1` | with PLAN v7.0 |
| `amr-active-learning/v7/aft_lgb/aft_obj.py` | `1e84eacba5543f41587d2ceb5992f7d881933fbeb43c52011c2fe670e3f8ee9b` | with PLAN v7.0 |

Verify with:

```bash
sha256sum amr-active-learning/v7/PLAN_v7.0_DRAFT_r6_decisions.md
```

Locked files were not edited when this repository was built. Some carry a "Prepared by Grok Bot (research assistant)" process line. Editing it would change the hash.

LineageGuard tags and hashes recorded in the reports: Study G plan tag `studyG-plan` fce8a1994789a8e34cee7aab8dcced64144c656a. Study H locked model sha256 `f8509247abfb945c13f343fb6a304001da2f86937cdcbeeb1e54ee3f983cd28b`. See `lineageguard-tb/paper/FACTS.md`.

## lgal history rewrite and hash map

The original lgal commits had an AI-assistant author identity and a local placeholder identity (`lgal@localhost`). The history was rewritten twice. Tree contents are unchanged. The first rewrite set the author and committer to `Nipun Gupta <nipun.gupta@example.invalid>`. A later rewrite set them to `Nipun Gupta <71698290+KESPREME@users.noreply.github.com>`. Commit hashes changed each time. `amr-active-learning/PLAN_v6.0.lock` and `amr-active-learning/lgal/docs/PLAN_v6.0.lock` cite the original hash `aba06b3` and were not edited.

| Original | After first rewrite | In this repository |
|---|---|---|
| `aba06b34bfde39b00abdb5b4d6f968583a73f158` | `8d362be603bad4cabfa6faa25bb3c58c28b2fb5e` | `48b7f182a7e2c71b2da2ccf70545541fde3d3183` |
| `4e007a6a5a280aca0911556fab780cda2319bc87` | `7f1a64c9b8737246b5d767c9b97dd8bc4bbf8dea` | `0ac801c6eb543b8cda237217ebe0319fe7ee94ee` |
| `f2a07e263093f07fbd0d70a89e29d580a8579d19` | `51114c25d16ce7671081b4aa74b3ce52fe2ccfc2` | `05702d2b3563854fc4028d84e89623bba5f9bf10` |
| `da92fff309e3211c6031c82ba5bc383adeaddc43` | `1505fec1c02e99b55eadcd23546b6bd5ed2a4b65` | `7b14a5062c2ebf213da3b28fe6e2c3932858a979` |
| `b8ec00b959b82b55c9b42cabed11ad340f30a7bc` | `0b1b6408f1a60b4cfc97c5dfecac725fe66cd679` | `5dedece9c959ea43a52bc3d5a3063ad599e4013f` |
| `a3283f1307378fc51b7ebe58815d3976773768ea` | `e01402170a8484a6b108a35030b118b5f2dbcdbe` | `5eeaf1d4adbc9e4be991e4fcb5d869c399945335` |
| `9baa00c69d5d93b3a2ca98d3339f7d06a67b6d7e` | `86b9bc157ef5c49f7c3ccf86de8c8db52fba80ab` | `4b36ce7e5d330f2d660963884031d6163f892e57` |

The history is in this repository through `git subtree add` at `amr-active-learning/lgal/`.

## Deviations and caveats

- Plan v7 deviations D1 to D5 are in `amr-active-learning/v7/DEVIATIONS.md`. D4 is a pooled-AUROC bug fix. Both versions of the result are kept.
- One accidental `head` print exposed the clade value of one genome. It was logged and not used. See `amr-active-learning/v7/v8_dev/DATA_ACCESS_LOG.md`.
- No sealed outer label, `clade_k` column or T' label was read in the AMR work. No sealed file was opened in the TB work.
- The v5.1, v6.0 and v7 genomes were seen in earlier screens. v7 is a pre-registered internal development study, never confirmatory.
- Per-genome phenotype tables and per-genome prediction files (including `v7/dev_sanity/results/oof_*.csv`) were left out. Regenerate them with `amr-active-learning/v7/loco/prep_loco.py` and `run_loco.py`.
- Study E and E2 numbers come from secondary summaries. Re-check them against the cloud repository.
