"""Export the exact audited periodic edges into a new candidate CIF."""
import argparse
import hashlib
import json
from pathlib import Path
import sys


SYMMETRY_TAGS = {
    "_space_group_symop_id",
    "_space_group_symop_operation_xyz",
    "_symmetry_equiv_pos_site_id",
    "_symmetry_equiv_pos_as_xyz",
}
BOND_TAGS = [
    "_geom_bond_atom_site_label_1",
    "_geom_bond_atom_site_label_2",
    "_geom_bond_distance",
    "_geom_bond_site_symmetry_1",
    "_geom_bond_site_symmetry_2",
]


def image_code(shift):
    if (not isinstance(shift, list) or len(shift) != 3
            or any(type(value) is not int or not -5 <= value <= 4 for value in shift)):
        raise ValueError(f"CIF symmetry code cannot encode lattice shift {shift}; rewrap the model and audit again")
    return "1_" + "".join(str(5 + value) for value in shift)


def export_text(cif_bytes, audit):
    from pymatgen.io.cif import CifFile

    if not isinstance(audit, dict) or audit.get("status") != "pass":
        raise ValueError("a passing audit is required")
    if audit.get("cif_sha256") != hashlib.sha256(cif_bytes).hexdigest():
        raise ValueError("audit does not match the exact input CIF")
    if not isinstance(audit.get("edges"), list):
        raise ValueError("audit has no explicit periodic edge list")
    cif = CifFile.from_str(cif_bytes.decode("utf-8-sig"))
    if len(cif.data) != 1:
        raise ValueError("expected one data block in the audited candidate")
    block = next(iter(cif.data.values()))
    removals = {tag for tag in block.data if tag.lower() in SYMMETRY_TAGS
                or tag.lower().startswith(("_geom_bond_", "_geom_bond.", "_ccdc_geom_bond_"))}
    block.loops = [
        retained for loop in block.loops
        if (retained := [tag for tag in loop if tag not in removals])
    ]
    for tag in removals:
        del block.data[tag]

    sym_id, sym_op = "_space_group_symop_id", "_space_group_symop_operation_xyz"
    block.data.update({sym_id: ["1"], sym_op: ["x,y,z"]})
    block.loops.append([sym_id, sym_op])
    rows = [
        (edge["a"], edge["b"], f"{edge['measured_distance_A']:.6f}", "1_555", image_code(edge["shift"]))
        for edge in audit["edges"]
    ]
    if rows:
        block.data.update({tag: list(column) for tag, column in zip(BOND_TAGS, zip(*rows))})
        block.loops.append(BOND_TAGS.copy())
    cif.comment = "# Candidate model or ordered derivative. Periodic bonds follow its audited graph."
    return str(cif).rstrip() + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cif", type=Path)
    parser.add_argument("audit", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--final-audit", type=Path, help="Verify unchanged geometry and write the final audit")
    args = parser.parse_args()
    try:
        if args.out.exists() or (args.final_audit and args.final_audit.exists()):
            raise ValueError("output files must have fresh names")
        if args.final_audit and args.final_audit.resolve() == args.out.resolve():
            raise ValueError("the CIF and audit outputs must differ")
        audit = json.loads(args.audit.read_text(encoding="utf-8-sig"))
        raw = args.cif.read_bytes()
        outgoing = export_text(raw, audit).encode("utf-8")
        if args.final_audit:
            from verify_candidate_export import verify

            proof = verify(raw, audit, outgoing)
            final_report = {
                **audit, "cif": str(args.out.resolve()),
                "cif_sha256": proof["final_cif_sha256"], "export_verification": proof,
                "input_audit": str(args.audit.resolve()),
            }
        with args.out.open("xb") as output:
            output.write(outgoing)
        if args.final_audit:
            with args.final_audit.open("x", encoding="utf-8", newline="\n") as output:
                output.write(json.dumps(final_report, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    except (ImportError, ValueError, OSError, KeyError, TypeError) as error:
        print(f"export_candidate_cif: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
