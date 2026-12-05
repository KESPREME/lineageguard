# Trading desk phases

The desk is paper-only, long-only Indian cash equities, with trading disabled. Only Phase 0 has files in this repository. Phase 1A to 1C.0 come from the project owner's notes. They are UNVERIFIED until the Quant Desk cloud repository is imported into `cloud/quant-desk/`.

```mermaid
flowchart LR
    P0A["Phase 0A: environment and dependencies"]
    P0B["Phase 0B: market data source research"]
    P0C["Phase 0C: SQLite ledger"]
    P1A["Phase 1A: event-driven simulator, UNVERIFIED"]
    P1B["Phase 1B: data qualification and settlement, UNVERIFIED"]
    P1C["Phase 1C.0: research design, UNVERIFIED"]
    P0A --> P0B --> P0C --> P1A --> P1B --> P1C
```

Phase 0 status in `trading-desk/audit/phase0-completion.json`: `INCOMPLETE_BLOCKED`. Phase 0A was partial, Phase 0B was source research only, and Phase 0C was not started when that file was written on 2026-11-07. The blockers listed there include missing historical TRI data and failed NSE archive downloads.
