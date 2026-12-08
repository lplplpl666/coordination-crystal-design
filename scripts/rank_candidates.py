"""Rank validated candidate CIFs without combining phase and growth evidence."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import sys

PHASE = ("reported", "analogue", "geometry", "unknown")
GROWTH = ("scxrd_reported", "analogue", "difficulty_reported", "unknown")
ROLES = ("target", "competitor", "control")
MODEL_SCOPES = ("connectivity_only", "packing_candidate")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def require_text(record, key):
    value = record.get(key)
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{key} must be nonempty text")
    return value.strip()


def evidence(record, allowed):
    if not isinstance(record, dict) or record.get("level") not in allowed:
        raise ValueError(f"evidence.level must be one of {allowed}")
    require_text(record, "reason")
    refs = record.get("sources", [])
    if not isinstance(refs, list) or any(not isinstance(ref, str) or not ref.strip() for ref in refs):
        raise ValueError("evidence.sources must be a list of source identifiers")
    if record["level"] in {"reported", "analogue", "scxrd_reported", "difficulty_reported"} and not refs:
        raise ValueError("reported or analogue evidence needs source identifiers")
    return record


def local_file(folder, value, suffix):
    raw = Path(value)
    path = (folder / raw).resolve()
    if raw.is_absolute() or not path.is_relative_to(folder) or path.suffix.lower() != suffix:
        raise ValueError(f"expected a relative {suffix} path inside the job folder")
    if not path.is_file():
        raise ValueError(f"missing file: {path}")
    return path


def assess(record, folder):
    if not isinstance(record, dict):
        raise ValueError("each candidate must be an object")
    candidate_id = require_text(record, "id")
    if not re.fullmatch(r"[A-Za-z0-9_-]+", candidate_id):
        raise ValueError("candidate id must use letters, numbers, underscores or hyphens")
    require_text(record, "system")
    require_text(record, "hypothesis")
    if record.get("role") not in ROLES:
        raise ValueError(f"role must be one of {ROLES}")
    phase = evidence(record.get("formation"), PHASE)
    evidence(record.get("growth"), GROWTH)

    if "model_scope" in record and record["model_scope"] not in MODEL_SCOPES:
        raise ValueError(f"{candidate_id}: model_scope must be one of {MODEL_SCOPES}")

    result = dict(record)
    result.pop("priority", None)
    result.pop("formation_priority", None)
    if record["role"] == "target" and phase["level"] != "unknown":
        result["formation_priority"] = PHASE.index(phase["level"]) + 1
    cif_name, audit_name = record.get("cif"), record.get("audit")
    if cif_name is None and audit_name is None:
        result.update(status="hold", reason="周期模型尚未验收")
        return result
    if not isinstance(cif_name, str) or not isinstance(audit_name, str):
        raise ValueError(f"{candidate_id}: cif and audit must be provided together")
    cif = local_file(folder, cif_name, ".cif")
    audit = read_json(local_file(folder, audit_name, ".json"))
    if not isinstance(audit, dict) or audit.get("status") not in {"pass", "review", "fail"}:
        raise ValueError(f"{candidate_id}: unrecognized audit status")
    digest = hashlib.sha256(cif.read_bytes()).hexdigest()
    if audit.get("cif_sha256") != digest:
        raise ValueError(f"{candidate_id}: audit does not match the current CIF bytes")
    state = {"pass": "eligible", "review": "hold", "fail": "exclude"}[audit["status"]]
    reason = {"eligible": "候选 CIF 验收通过", "hold": "CIF 审计需要复核", "exclude": "当前 CIF 未通过审计"}[state]
    result.update(status=state, reason=reason)
    if state == "exclude":
        result.pop("formation_priority", None)
    if state == "eligible" and "formation_priority" in result:
        result["priority"] = result["formation_priority"]
    return result


def rank_candidates(manifest, folder):
    if not isinstance(manifest, dict) or manifest.get("schema_version") != 1:
        raise ValueError("expected a candidate manifest with schema_version 1")
    records = manifest.get("candidates")
    if not isinstance(records, list) or not records:
        raise ValueError("candidates must be a nonempty array")
    seen = set()
    by_system = {}
    for candidate in records:
        result = assess(candidate, folder)
        candidate_id = result["id"]
        if candidate_id in seen:
            raise ValueError(f"duplicate candidate id: {candidate_id}")
        seen.add(candidate_id)
        by_system.setdefault(result["system"], []).append(result)
    for group in by_system.values():
        group.sort(key=lambda item: ({"eligible": 0, "hold": 1, "exclude": 2}[item["status"]],
                                     ROLES.index(item["role"]), item.get("priority", 99), item["id"]))
    return {"schema_version": 1, "systems": by_system}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        manifest = args.manifest.resolve()
        if args.out.resolve().parent != manifest.parent:
            raise ValueError("save the ranking beside its manifest so its relative paths remain valid")
        result = rank_candidates(read_json(manifest), manifest.parent)
        with args.out.open("x", encoding="utf-8", newline="\n") as output:
            json.dump(result, output, ensure_ascii=False, indent=2, allow_nan=False)
            output.write("\n")
    except (ValueError, OSError) as error:
        print(f"rank_candidates: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
