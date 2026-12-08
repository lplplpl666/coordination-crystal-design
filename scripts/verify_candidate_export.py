"""Check that a candidate CIF export preserves audited content and bond images."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
import re
import sys

from pymatgen.io.cif import CifFile

from export_candidate_cif import BOND_TAGS, SYMMETRY_TAGS


def read_block(content):
    cif = CifFile.from_str(content.decode("utf-8-sig"))
    if len(cif.data) != 1:
        raise ValueError("expected exactly one CIF data block")
    return next(iter(cif.data.values()))


def is_replaced(tag):
    tag = tag.lower()
    return tag in SYMMETRY_TAGS or tag.startswith(("_geom_bond_", "_geom_bond.", "_ccdc_geom_bond_"))


def protected_data(block):
    data = {tag: value for tag, value in block.data.items() if not is_replaced(tag)}
    loops = [tuple(tag for tag in loop if not is_replaced(tag)) for loop in block.loops]
    return data, Counter(loop for loop in loops if loop)


def decode_image(code):
    if not re.fullmatch(r"1_[0-9]{3}", code):
        raise ValueError(f"invalid P1 image code {code!r}")
    return tuple(int(digit) - 5 for digit in code[2:])


def verify(raw, audit, final):
    raw_hash = sha256(raw).hexdigest()
    if audit.get("status") != "pass" or audit.get("cif_sha256") != raw_hash:
        raise ValueError("the passing audit must match the raw CIF byte for byte")
    before, after = read_block(raw), read_block(final)
    if protected_data(before) != protected_data(after):
        raise ValueError("cell, atom rows, or another non-bond CIF field changed")
    expected_symmetry = {
        "_space_group_symop_id": ["1"],
        "_space_group_symop_operation_xyz": ["x,y,z"],
    }
    if {tag: value for tag, value in after.data.items() if tag.lower() in SYMMETRY_TAGS} != expected_symmetry:
        raise ValueError("outgoing CIF must contain only the explicit identity operator with id 1")
    expected = audit["edges"]
    actual_tags = {tag for tag in after.data if is_replaced(tag) and tag.lower() not in SYMMETRY_TAGS}
    if actual_tags != (set(BOND_TAGS) if expected else set()):
        raise ValueError("outgoing bond tags do not match the audited export")
    bond_loops = [loop for loop in after.loops if any(tag in actual_tags for tag in loop)]
    if bond_loops != ([BOND_TAGS] if expected else []):
        raise ValueError("expected one correctly ordered periodic bond loop when edges are present")
    actual = list(zip(*(after.data[tag] for tag in BOND_TAGS), strict=True)) if expected else []
    for edge, row in zip(expected, actual, strict=True):
        a, b, distance, from_code, to_code = row
        distance = float(distance)
        audited = edge["measured_distance_A"]
        if ((a, b) != (edge["a"], edge["b"]) or decode_image(from_code) != (0, 0, 0)
                or decode_image(to_code) != tuple(edge["shift"])
                or not isfinite(distance) or abs(distance - audited) > 0.00000051):
            raise ValueError(f"outgoing periodic bond does not match audited edge {edge['a']}–{edge['b']}")
    return {"status": "verified_bond_roundtrip", "raw_cif_sha256": raw_hash,
            "final_cif_sha256": sha256(final).hexdigest(), "edges_verified": len(actual)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("audit", type=Path)
    parser.add_argument("final", type=Path)
    args = parser.parse_args()
    try:
        audit = json.loads(args.audit.read_text(encoding="utf-8-sig"))
        print(json.dumps(verify(args.raw.read_bytes(), audit, args.final.read_bytes()), indent=2))
    except (ValueError, TypeError, KeyError, AttributeError, OSError) as error:
        print(f"verify_candidate_export: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
