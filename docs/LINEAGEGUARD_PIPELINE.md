# LineageGuard TB pipeline

The project asks whether a language-model-guided or machine-learning correction of a tuberculosis drug-resistance model survives a change of lineage. All evidence is development-only. No sealed outer label was opened.

## Stages 1 to 8

```mermaid
flowchart TD
    S1["Stage 1: pipeline, config, dev pilot on fold L4 source"]
    S2["Stage 2: WHO mapping, SNP distances, throwaway-key sealing test"]
    S3["Stage 3: oracle headroom, LLM smoke test"]
    A{"Study A and B headroom veto"}
    S4["Stage 4: Study A and B reported as not tested"]
    S5["Stage 5: Study C ceiling gate G0"]
    S6["Stage 6: screen of other drugs"]
    S7["Stage 7: Study D, EMB, k = 50"]
    S8["Stage 8: exploratory arm comparison"]
    S1 --> S2 --> S3 --> A
    A -->|"veto fired for RIF and INH"| S4
    S4 --> S5
    S5 -->|"G0 failed, no Study C method run"| S6
    S6 -->|"only EMB carried forward"| S7
    S7 --> S8
```

## Studies E to H and the genotyping bridges

```mermaid
flowchart TD
    E["Study E and E2: ordinal MIC model, EMB"]
    F["Study F: ETH discrimination"]
    G["Study G: ETH two-stage rescue, leave-one-lineage-out"]
    G1{"Gate G1"}
    H["Study H: phylogeny-guarded rescue, rule frozen A45"]
    B1["Bridge 1: 100 CRyPTIC isolates"]
    B2["Bridge 2: one-shot, 100 isolates plus 5 replacements"]
    X["External test not run"]
    E --> F --> G --> G1
    G1 -->|"fail"| H
    H --> B1
    B1 -->|"fail on G2"| B2
    B2 -->|"fail on G5 only"| X
```

Stage names follow the stage reports in `lineageguard-tb/`. Study E and E2 figures are marked as secondary sources in `lineageguard-tb/paper/FACTS.md` and need a re-check against the cloud repository before citation.
