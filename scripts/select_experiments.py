"""Select an interpretable experiment matrix from authored recipes."""

import argparse
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction
import json
from pathlib import Path

from rank_candidates import require_text
from render_experiment_table import Experiment, reject_constant


AXES = ("concentration", "acid_feed", "solvent", "temperature", "ligand_feed")
ROLES = ("anchor", "alternate", "control", "comparison")
SUPPORT = ("reported", "analogue", "proposal", "unsupported")
PROGRAM = ("dwell_h", "setup", "thermal_program", "cooling")


def field(record, key):
    return (record.get(key) or {}).get("value")


def recipe(row):
    liquids = Counter()
    charges = {}
    for liquid in row["liquids"]:
        identity = field(liquid, "identity").strip()
        liquids[identity] += field(liquid, "ml")
        charges[liquid.get("charge_id")] = identity
    reagents = Counter()
    for reagent in row["reagents"]:
        stock = field(reagent, "stock_id")
        key = (reagent["role"], field(reagent, "identity").strip(),
               field(reagent, "metal_atoms_per_unit") if reagent["role"] == "metal" else None,
               charges[stock] if stock else None,
               field(reagent, "stock_concentration_mol_L"))
        reagents[key] += field(reagent, "mmol")
    return {
        "liquids": dict(liquids),
        "volume": field(row, "total_volume_ml") or sum(liquids.values()),
        "reagents": dict(reagents),
        "temperature": field(row, "temperature_c"),
        "program": tuple(field(row, key) for key in PROGRAM),
    }


def fractions(amounts, total):
    return {key: Fraction(value) / Fraction(total) for key, value in amounts.items()}


def metal_amount(reagents):
    return sum(amount * key[2] for key, amount in reagents.items() if key[0] == "metal")


def different_conditions(left, right):
    """Compare concentration, relative composition, and process conditions."""
    left_metal = metal_amount(left["reagents"])
    right_metal = metal_amount(right["reagents"])
    if not left_metal or not right_metal:
        return left != right
    return (
        fractions(left["reagents"], left_metal) != fractions(right["reagents"], right_metal)
        or fractions(left["liquids"], sum(left["liquids"].values()))
        != fractions(right["liquids"], sum(right["liquids"].values()))
        or Fraction(left_metal) / Fraction(left["volume"]) != Fraction(right_metal) / Fraction(right["volume"])
        or left["temperature"] != right["temperature"]
        or left["program"] != right["program"]
    )


def is_single_axis(axis, baseline, changed, reagent):
    left, right = baseline.copy(), changed.copy()
    if axis == "temperature":
        return left.pop("temperature") != right.pop("temperature") and left == right
    if axis == "solvent":
        return left.pop("liquids") != right.pop("liquids") and left == right
    if axis in ("acid_feed", "ligand_feed"):
        role = "additive" if axis == "acid_feed" else "ligand"

        def varied(key):
            return key[:2] == (role, reagent)

        baseline_amounts = {key: value for key, value in left["reagents"].items() if varied(key)}
        changed_amounts = {key: value for key, value in right["reagents"].items() if varied(key)}
        for record in (left, right):
            record["reagents"] = {key: value for key, value in record["reagents"].items() if not varied(key)}
        identity_consistent = not baseline_amounts or not changed_amounts or baseline_amounts.keys() == changed_amounts.keys()
        return identity_consistent and sum(baseline_amounts.values()) != sum(changed_amounts.values()) and left == right

    left_metal, right_metal = (metal_amount(record["reagents"]) for record in (left, right))
    if not left_metal or not right_metal:
        return False
    left_conc = Fraction(left_metal) / Fraction(left.pop("volume"))
    right_conc = Fraction(right_metal) / Fraction(right.pop("volume"))
    for record, metal in ((left, left_metal), (right, right_metal)):
        record["reagents"] = fractions(record["reagents"], metal)
        record["liquids"] = fractions(record["liquids"], sum(record["liquids"].values()))
    return left_conc != right_conc and left == right


def assess_rows(rows, out_dir):
    results = {}
    for index, row in enumerate(rows):
        if not isinstance(row, dict):
            raise ValueError("each experiment must be an object")
        experiment_id = require_text(row, "experiment_id")
        candidate_id = require_text(row, "candidate_id")
        if experiment_id in results:
            raise ValueError(f"duplicate experiment_id: {experiment_id}")
        system = require_text(row, "system") if row.get("system") is not None else None
        metadata = row.get("selection")
        if not isinstance(metadata, dict):
            raise ValueError(f"{experiment_id}: missing selection object")
        role, support = metadata.get("role"), metadata.get("support")
        if role not in ROLES or support not in SUPPORT:
            raise ValueError(f"{experiment_id}: selection.role or selection.support is invalid")
        require_text(metadata, "rationale")
        evidence = require_text(metadata, "evidence") if support != "unsupported" else None
        if metadata.get("family") is not None or role == "alternate":
            require_text(metadata, "family")
        priority = metadata.get("priority", Decimal(0))
        if not isinstance(priority, (int, Decimal)) or isinstance(priority, bool) or priority != int(priority):
            raise ValueError(f"{experiment_id}: selection.priority must be an integer")
        if role == "control":
            require_text(metadata, "purpose")
        if role == "comparison":
            require_text(metadata, "paired_with")
            if metadata.get("axis") not in AXES:
                raise ValueError(f"{experiment_id}: unknown comparison axis")
            if metadata["axis"] in ("acid_feed", "ligand_feed"):
                require_text(metadata, "reagent")
        experiment = Experiment(row, out_dir)
        experiment.render()
        issues = list(experiment.issues)
        if support == "unsupported" or (role in ("anchor", "alternate") and support == "proposal"):
            issues.append("缺少复用或近似先例支持" if role in ("anchor", "alternate") else "条件依据不足")
        results[experiment_id] = {
            "row": row, "system": system, "candidate": candidate_id, "metadata": metadata,
            "evidence": evidence.casefold() if evidence else None, "issues": issues,
            "order": (-priority, SUPPORT.index(support), index),
            "recipe": recipe(row) if not issues else None,
        }
    return results


def select(data, budget, out_dir):
    if not isinstance(data, dict) or not isinstance(data.get("experiments"), list) or not data["experiments"]:
        raise ValueError("plan.experiments must be a non-empty list")
    runs = assess_rows(data["experiments"], out_dir)
    grouped = defaultdict(list)
    for experiment_id in sorted(runs, key=lambda key: runs[key]["order"]):
        grouped[runs[experiment_id]["system"]].append(experiment_id)
    anchors = {}
    for system, ids in grouped.items():
        anchors[system] = next((key for key in ids if not runs[key]["issues"]
                                and runs[key]["metadata"]["role"] == "anchor"), None)

    for run in runs.values():
        if run["issues"]:
            continue
        metadata = run["metadata"]
        if metadata["role"] == "alternate":
            anchor = next((runs[key] for key in grouped[run["system"]]
                           if runs[key]["candidate"] == run["candidate"]
                           and runs[key]["metadata"]["role"] == "anchor" and not runs[key]["issues"]), None)
            if not anchor:
                run["issues"].append("需要同体系同一目标候选的基线")
            elif (anchor["evidence"] == run["evidence"]
                  or anchor["metadata"].get("family") == metadata["family"]
                  or not different_conditions(anchor["recipe"], run["recipe"])):
                run["issues"].append("替代路线需要独立证据及不同的实际条件")
    for run in runs.values():
        metadata = run["metadata"]
        if metadata["role"] == "comparison" and not run["issues"]:
            base = runs.get(metadata["paired_with"].strip())
            if (not base or base["issues"] or base["candidate"] != run["candidate"] or base["system"] != run["system"]
                    or base["metadata"]["role"] not in ("anchor", "alternate")):
                run["issues"].append("配对基准须为同候选同体系下依据齐备的基线或替代路线")
            elif not is_single_axis(metadata["axis"], base["recipe"], run["recipe"], metadata.get("reagent", "").strip()):
                run["issues"].append("实际投料或工艺无法核对为指定单变量变化")

    selected = []
    reasons = {}

    def take(key):
        if key in selected or runs[key]["issues"] or len(selected) >= budget:
            return False
        run = runs[key]
        metadata = run["metadata"]
        peers = [runs[other] for other in selected if runs[other]["system"] == run["system"]]
        if any(peer["recipe"] == run["recipe"] for peer in peers):
            reasons[key] = "同体系已有相同操作条件"
            return False
        if metadata["role"] == "control" and any(
            peer["metadata"].get("purpose") == metadata["purpose"] for peer in peers
        ):
            reasons[key] = "同体系已有相同判别目的的对照"
            return False
        if metadata["role"] == "alternate" and any(
            peer["metadata"]["role"] == "alternate"
            and (peer["metadata"]["family"] == metadata["family"] or peer["evidence"] == run["evidence"])
            for peer in peers
        ):
            reasons[key] = "同体系已覆盖此替代路线或证据"
            return False
        if metadata["role"] == "comparison" and metadata["paired_with"].strip() not in selected:
            reasons[key] = "配对基准未入选"
            return False
        selected.append(key)
        reasons.pop(key, None)
        return True

    for key in anchors.values():
        if key is not None:
            take(key)
    # Cover different roles and axes across systems before repeating one.
    tiers = [
        ("alternate", None), ("control", None),
        *(("comparison", axis) for axis in AXES),
        ("anchor", None),
    ]
    while len(selected) < budget:
        start = len(selected)
        for role, axis in tiers:
            for ids in grouped.values():
                for key in ids:
                    metadata = runs[key]["metadata"]
                    if metadata["role"] == role and (axis is None or metadata["axis"] == axis) and take(key):
                        break
        if len(selected) == start:
            break

    report = {"budget": budget, "selected": selected, "omitted": [], "coverage": []}
    for key, run in runs.items():
        if key in selected:
            continue
        why = reasons.get(key)
        if why is None and run["metadata"]["role"] == "comparison" and run["metadata"]["paired_with"].strip() not in selected:
            why = "配对基准未入选"
        report["omitted"].append({"experiment_id": key, "draft": bool(run["issues"]),
                                  "reasons": run["issues"] or [why or "本轮预算内未入选"]})
    for system, ids in grouped.items():
        picked = [runs[key]["metadata"] for key in ids if key in selected]
        roles = {item["role"] for item in picked}
        axes = {item.get("axis") for item in picked if item["role"] == "comparison"}
        report["coverage"].append({"system": system, "missing_roles": [role for role in ROLES if role not in roles],
                                   "untested_pair_axes": [axis for axis in AXES if axis not in axes]})
    return {**data, "experiments": [runs[key]["row"] for key in selected]}, report


def format_json(value, depth=0):
    """Keep authored numeric values exact when writing the selected rows."""
    if isinstance(value, Decimal):
        return str(value)
    if isinstance(value, dict) and value:
        parts = [f"{json.dumps(key, ensure_ascii=False)}: {format_json(item, depth + 1)}"
                 for key, item in value.items()]
        opening, closing = "{", "}"
    elif isinstance(value, list) and value:
        parts = [format_json(item, depth + 1) for item in value]
        opening, closing = "[", "]"
    else:
        return json.dumps(value, ensure_ascii=False)
    indent = "  " * (depth + 1)
    return opening + "\n" + indent + (",\n" + indent).join(parts) + "\n" + "  " * depth + closing


def write_json(path, content):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(format_json(content) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path)
    parser.add_argument("--budget", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    try:
        if args.budget < 1:
            raise ValueError("--budget must be at least 1")
        for target in (args.out, args.report):
            if target and target.exists():
                raise FileExistsError(target)
        if args.report and args.out.resolve() == args.report.resolve():
            raise ValueError("--out and --report must differ")
        source = args.plan.read_text(encoding="utf-8-sig")
        data = json.loads(source, parse_float=Decimal, parse_int=Decimal, parse_constant=reject_constant)
        plan, report = select(data, args.budget, args.out.resolve().parent)
        if args.report:
            write_json(args.report, report)
        if not plan["experiments"]:
            raise ValueError("no supported, complete experiment fits the current plan")
        write_json(args.out, plan)
        if not args.report:
            print(json.dumps(report, ensure_ascii=True, indent=2))
    except (ValueError, OSError, ArithmeticError) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
