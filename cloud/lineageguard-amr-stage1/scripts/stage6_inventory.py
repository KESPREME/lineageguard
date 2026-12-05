"""Stage 6 inventory. Read-only. No fit. No sealed path.

The eligibility rule in config/stage6_eligibility_rule.yaml is already committed.
This script applies it. It does not write under data/raw, data/derived, or data/sealed.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import re
from pathlib import Path

import python_calamine
import yaml

from core.paths import RAW, ROOT
from core.timeutil import now_stamps
from data_build.dedup import deduplicate
import pandas as pd

from data_build.io_tables import read_table
from data_build.labels import LINEAGE_MAP, build_labels, role1_pre_dedup_counts
from features.catalogue import parse_group

OUT = ROOT / "outputs" / "stage6" / "inventory.json"
LINEAGES = ("L1", "L2", "L3", "L4")
OUTER = ("L2", "L3", "L4")
NOT_SCREENED = {"RIF", "INH"}


def _finite(text: str) -> float | None:
    value = str(text).strip()
    if value.startswith("<=") or value.startswith(">") or value.startswith("<"):
        return None
    try:
        return float(value)
    except ValueError:
        return None


def plate_boundary(layout, drug: str) -> dict:
    """Shared UKMYC5/UKMYC6 maximum finite concentration labelled S.

    Returns the boundary only when both designs exist, agree, and the next
    finite well is R. MYCOTB is ignored.
    """
    frame = layout.reset_index() if "DRUG" not in layout.columns else layout
    found = {}
    for design in ("UKMYC5", "UKMYC6"):
        part = frame[(frame["DRUG"] == drug) & (frame["PLATEDESIGN"] == design)]
        if part.empty:
            return {"ecoff_mg_l": None, "reason": f"absent from {design}"}
        scored = []
        for _, row in part.iterrows():
            number = _finite(row["CONC"])
            if number is None:
                continue
            scored.append((number, str(row["BINARY_PHENOTYPE"])))
        if not scored:
            return {"ecoff_mg_l": None, "reason": f"no finite concentration on {design}"}
        susceptible = [number for number, call in scored if call == "S"]
        resistant = [number for number, call in scored if call == "R"]
        if not susceptible or not resistant:
            return {"ecoff_mg_l": None, "reason": f"incomplete S/R boundary on {design}"}
        s_max = max(susceptible)
        r_min = min(resistant)
        if r_min <= s_max:
            return {"ecoff_mg_l": None, "reason": f"S and R overlap on {design}"}
        if any(call == "S" and number > s_max for number, call in scored):
            return {"ecoff_mg_l": None, "reason": f"S above the boundary on {design}"}
        found[design] = s_max
    if found["UKMYC5"] != found["UKMYC6"]:
        return {
            "ecoff_mg_l": None,
            "reason": "UKMYC5 and UKMYC6 disagree",
            "ukmyc5": found["UKMYC5"],
            "ukmyc6": found["UKMYC6"],
        }
    return {
        "ecoff_mg_l": found["UKMYC5"],
        "reason": "shared maximum finite UKMYC concentration labelled S; next finite well is R",
        "ukmyc5": found["UKMYC5"],
        "ukmyc6": found["UKMYC6"],
    }


def _counts(frame) -> dict:
    out = {}
    for code in LINEAGES:
        part = frame[frame["LINEAGE_CODE"] == code]
        out[code] = {
            "R": int((part["BINARY_PHENOTYPE"] == "R").sum()),
            "S": int((part["BINARY_PHENOTYPE"] == "S").sum()),
        }
    return out


def _source_folds(counts: dict) -> dict:
    folds = {}
    any_eligible = False
    for held in OUTER:
        source_codes = [code for code in LINEAGES if code != held]
        source_r = sum(counts[code]["R"] for code in source_codes)
        targets = {}
        for code in source_codes:
            if counts[code]["R"] >= 10:
                targets[code] = counts[code]["R"]
        eligible = source_r >= 30 and len(targets) >= 1
        any_eligible = any_eligible or eligible
        folds[f"fold_{held}"] = {
            "source_lineages": source_codes,
            "source_resistant": int(source_r),
            "pseudo_targets_resistant": targets,
            "eligible": eligible,
        }
    return {"folds": folds, "any_eligible": any_eligible}


def who_table(path: Path) -> tuple[dict, dict]:
    workbook = python_calamine.CalamineWorkbook.from_path(str(path))
    rows = workbook.get_sheet_by_name("Graded_Mutation_List").to_python()
    header_index = next(i for i, row in enumerate(rows) if row and row[0] == "drug")
    header = rows[header_index]
    if "FINAL CONFIDENCE GRADING" not in str(header[68]):
        raise RuntimeError(f"WHO final-grade header changed: {header[68]!r}")
    by_name: dict[str, dict] = {}
    for row in rows[header_index + 1 :]:
        if not row or not row[0]:
            continue
        name = str(row[0])
        slot = by_name.setdefault(
            name,
            {"rows": 0, "group_1": 0, "group_2": 0, "by_grade": {}, "genes": {}},
        )
        slot["rows"] += 1
        grade = parse_group(row[68]) or "unparsed"
        slot["by_grade"][grade] = slot["by_grade"].get(grade, 0) + 1
        if grade == "1":
            slot["group_1"] += 1
        elif grade == "2":
            slot["group_2"] += 1
        gene = str(row[1]) if row[1] else ""
        if gene:
            genes = slot["genes"].setdefault(gene, {"rows": 0, "group_1_or_2": 0})
            genes["rows"] += 1
            if grade in {"1", "2"}:
                genes["group_1_or_2"] += 1
    coordinates = _gene_coordinates(workbook)
    return by_name, coordinates


def _gene_coordinates(workbook) -> dict[str, dict]:
    """Left and Right from the WHO Gene_Coordinates sheet. Strand from the Rv ID suffix in the same row.

    An Rv ID ending in c is the minus strand. Any other Rv ID is the plus strand.
    This is accepted for a fit only when it reproduces every locus in config/study.yaml.
    """
    sheet = "Gene_Coordinates"
    if sheet not in workbook.sheet_names:
        return {}
    rows = workbook.get_sheet_by_name(sheet).to_python()
    header_index = next(
        (i for i, row in enumerate(rows) if row and any(str(cell).lower() == "gene" for cell in row)),
        None,
    )
    if header_index is None:
        return {}
    header = [str(cell).strip().lower() if cell is not None else "" for cell in rows[header_index]]
    index = {name: position for position, name in enumerate(header)}
    found = {}
    for row in rows[header_index + 1 :]:
        if not row or row[index["gene"]] in (None, ""):
            continue
        gene = str(row[index["gene"]])
        rv = str(row[index["rv id"]])
        left = int(row[index["left"]])
        right = int(row[index["right"]])
        found[gene] = {
            "gene": gene,
            "rv_id": rv,
            "start": left,
            "end": right,
            "strand": "-" if rv.endswith("c") else "+",
            "source": "WHO Gene_Coordinates Left/Right; strand from the Rv ID suffix in the same row",
        }
    return found


def drug_codes() -> dict[str, str]:
    text = gzip.open(RAW / "cryptic" / "DRUG_CODES.csv.gz", "rt").read().splitlines()
    out = {}
    for line in text[1:]:
        if not line.strip():
            continue
        code, name = line.split(",", 1)
        out[code] = name
    return out


def main() -> None:
    rule = yaml.safe_load((ROOT / "config" / "stage6_eligibility_rule.yaml").read_text())
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text())
    phenotypes = read_table(RAW / "cryptic" / "UKMYC_PHENOTYPES.parquet")
    plates = read_table(RAW / "cryptic" / "UKMYC_PLATES.parquet")
    genomes = read_table(RAW / "cryptic" / "GENOMES.parquet")
    wgs = read_table(RAW / "cryptic" / "WGS_SAMPLES.parquet")
    layout_path = RAW / "cryptic" / "PLATE_LAYOUT.parquet"
    from core.audit import assert_table_allowed

    assert_table_allowed(layout_path)
    layout = pd.read_parquet(layout_path).reset_index()
    present = sorted(phenotypes["DRUG"].astype(str).unique())
    codes = drug_codes()
    who, coordinates = who_table(RAW / "who" / "web_annex_b.bin")
    who_by_lower = {name.lower(): name for name in who}

    checks = {}
    for drug, expected in (("RIF", 0.5), ("INH", 0.1)):
        boundary = plate_boundary(layout, drug)
        checks[drug] = {
            "plate": boundary,
            "study_yaml": float(study["drugs"][drug]["ecoff_mg_l"]),
            "matches_study_yaml": boundary["ecoff_mg_l"] == expected,
        }
    if not all(item["matches_study_yaml"] for item in checks.values()):
        raise RuntimeError(f"Plate ECOFF rule failed the RIF/INH check: {checks}")

    locus_check = []
    for drug, entries in study["loci"].items():
        for entry in entries:
            observed = coordinates.get(entry["gene"])
            matches = bool(
                observed
                and observed["start"] == int(entry["start"])
                and observed["end"] == int(entry["end"])
                and observed["strand"] == entry["strand"]
            )
            locus_check.append(
                {
                    "drug": drug,
                    "gene": entry["gene"],
                    "study_yaml": {
                        "start": int(entry["start"]),
                        "end": int(entry["end"]),
                        "strand": entry["strand"],
                    },
                    "who_sheet": observed if observed else "UNVERIFIED",
                    "matches": matches,
                    "on_sheet": observed is not None,
                }
            )
    # A gene on the sheet is usable when every study.yaml gene that is also on
    # the sheet matches. A study.yaml gene absent from the sheet stays
    # UNVERIFIED and does not void the other genes.
    on_sheet = [item for item in locus_check if item["on_sheet"]]
    coordinates_trusted = bool(on_sheet) and all(item["matches"] for item in on_sheet)

    drugs = {}
    wanted = sorted(set(codes) | set(present))
    for code in wanted:
        name = codes.get(code)
        who_name = who_by_lower.get(name.lower()) if name else None
        coverage = who.get(who_name) if who_name else None
        boundary = plate_boundary(layout, code)
        raw_rows = int((phenotypes["DRUG"] == code).sum())
        entry = {
            "drug_code": code,
            "drug_name": name if name else "UNVERIFIED",
            "phenotype_rows": raw_rows,
            "ecoff_mg_l": boundary["ecoff_mg_l"],
            "ecoff_reason": boundary["reason"],
            "who_name": who_name if who_name else "UNVERIFIED",
            "who_rows": None if coverage is None else coverage["rows"],
            "who_group_1": None if coverage is None else coverage["group_1"],
            "who_group_2": None if coverage is None else coverage["group_2"],
            "who_by_grade": None if coverage is None else coverage["by_grade"],
            "who_genes": None if coverage is None else coverage["genes"],
            "screened": code not in NOT_SCREENED,
        }
        reasons = []
        if code in NOT_SCREENED:
            reasons.append("not screened; Studies A, B, and C stay nulls")
        if raw_rows == 0:
            reasons.append("no phenotype rows")
        if boundary["ecoff_mg_l"] is None:
            reasons.append(f"ECOFF UNVERIFIED: {boundary['reason']}")
        if who_name is None:
            reasons.append("WHO name UNVERIFIED")
        elif coverage is None or coverage["group_1"] + coverage["group_2"] == 0:
            reasons.append("no WHO Group 1 or Group 2 row")
        if raw_rows:
            entry["role1_pre_dedup"] = role1_pre_dedup_counts(phenotypes, plates, genomes, code)
        if raw_rows and boundary["ecoff_mg_l"] is not None:
            labels, exclusions = build_labels(
                phenotypes,
                plates,
                genomes,
                code,
                float(boundary["ecoff_mg_l"]),
            )
            deduped, dedup_counts = deduplicate(labels, wgs)
            after = _counts(deduped)
            folds = _source_folds(after)
            entry["exclusions"] = exclusions
            entry["dedup"] = dedup_counts
            entry["after_dedup"] = after
            entry["source_folds"] = folds["folds"]
            if code not in NOT_SCREENED and not folds["any_eligible"]:
                reasons.append(
                    "fewer than 30 resistant isolates in every source fold, or no pseudo-target with at least 10"
                )
            genes = coverage["genes"] if coverage else {}
            located = {}
            for gene, spec in genes.items():
                coord = coordinates.get(gene)
                located[gene] = {
                    "catalogue_rows": spec["rows"],
                    "group_1_or_2": spec["group_1_or_2"],
                    "coordinates": coord if coord else "UNVERIFIED",
                }
            entry["gene_coordinates"] = located
            if code not in NOT_SCREENED and genes:
                protected_genes = [gene for gene, spec in genes.items() if spec["group_1_or_2"] > 0]
                if not coordinates_trusted:
                    reasons.append("gene-coordinate rule failed the study.yaml locus check")
                missing = [gene for gene in protected_genes if gene not in coordinates]
                if missing:
                    reasons.append("gene coordinates UNVERIFIED: " + ",".join(sorted(missing)))
        entry["ineligible_reasons"] = reasons
        entry["eligible_for_fit"] = code not in NOT_SCREENED and not reasons
        drugs[code] = entry
        print(code, "rows", raw_rows, "eligible", entry["eligible_for_fit"], flush=True)

    payload = {
        "stamps": now_stamps(),
        "rule_file": "config/stage6_eligibility_rule.yaml",
        "minimum_resistant_per_source_fold": rule["minimum_resistant_isolates_per_source_fold"],
        "minimum_resistant_per_pseudo_target": rule["minimum_resistant_isolates_per_pseudo_target"],
        "ecoff_check_against_study_yaml": checks,
        "locus_check_against_study_yaml": locus_check,
        "coordinates_trusted": coordinates_trusted,
        "who_drug_names": sorted(who),
        "gene_coordinate_header_genes": sorted(coordinates)[:],
        "phenotype_drug_codes": present,
        "drugs": drugs,
        "sealed_files_opened": False,
        "raw_files_modified": False,
    }
    encoded = json.dumps(payload, indent=2, sort_keys=True, default=str).encode()
    payload["sha256"] = hashlib.sha256(encoded).hexdigest()
    # The hash is of the document without this field. Readers hash the same way.
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, indent=2, sort_keys=True, default=str) + "\n")
    print("WROTE", OUT, "sha256_without_field", payload["sha256"])


if __name__ == "__main__":
    main()
