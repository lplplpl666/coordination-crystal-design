#!/usr/bin/env python3
"""Audit an ordered P1 candidate against a declared chemistry graph."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
import re
from math import isfinite
from pathlib import Path
import sys
import warnings


ZERO = (0, 0, 0)
TOLERANCE_A = 1e-6


def require(condition, message):
    if not condition:
        raise ValueError(message)


def integer(value):
    return type(value) is int


def number(value):
    return type(value) in (int, float) and isfinite(value)


def note(report, status, message):
    report["notes"].append({"status": status, "message": message})


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def negate(vector):
    return tuple(-value for value in vector)


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return (y * w - z * v, z * u - x * w, x * v - y * u)


def translation_rank(vectors):
    if not vectors:
        return 0
    first = vectors[0]
    for vector in vectors[1:]:
        normal = cross(first, vector)
        if normal != ZERO:
            return 3 if any(sum(x * y for x, y in zip(normal, v)) for v in vectors) else 2
    return 1


def components(vertices, edges):
    adjacency = defaultdict(list)
    for a, b, shift in edges:
        adjacency[a].append((b, shift))
        adjacency[b].append((a, negate(shift)))
    visited = set()
    for start in sorted(vertices):
        if start in visited:
            continue
        placements = {start: ZERO}
        queue = [start]
        cycles = []
        for a in queue:
            for b, shift in adjacency[a]:
                target = add(placements[a], shift)
                if b not in placements:
                    placements[b] = target
                    queue.append(b)
                else:
                    residual = add(target, negate(placements[b]))
                    if residual != ZERO:
                        cycles.append(residual)
        visited.update(placements)
        yield {"sites": sorted(placements), "dimension": translation_rank(cycles)}


def central_number(value):
    try:
        return float(re.sub(r"\([^)]*\)$", "", str(value)))
    except ValueError:
        return None


def parse_candidate(path, reader, report, name, formula):
    diagnostics = report["parsers"][name] = {"success": False}
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            structure = reader(path)
        diagnostics.update(success=True, atom_count=len(structure), formula=formula(structure),
                           warnings=[str(item.message) for item in caught])
    except ModuleNotFoundError:
        raise
    except Exception as error:
        diagnostics.update(success=False, error=f"{type(error).__name__}: {error}")
        return None
    return structure


def read_cif(path, report):
    import numpy as np
    from ase.geometry import minkowski_reduce
    from ase.io import read as ase_read
    from pymatgen.core import Element, Lattice
    from pymatgen.io.cif import CifFile, CifParser

    blocks = CifFile.from_file(path).data
    require(len(blocks) == 1, "Expected exactly one CIF data block")
    block = next(iter(blocks.values()))
    data = {tag.lower(): value for tag, value in block.data.items()}
    declared_p1 = False
    for key in ("_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m"):
        if key in data:
            require("".join(data[key].upper().split()) == "P1", f"{key} must declare P1")
            declared_p1 = True
    for key in ("_space_group_it_number", "_symmetry_int_tables_number"):
        if key in data:
            require(central_number(data[key]) == 1, f"{key} must declare space-group number 1")
            declared_p1 = True
    for key in ("_space_group_name_hall", "_symmetry_space_group_name_hall"):
        if key in data:
            require("".join(data[key].upper().split()) == "P1", f"{key} must declare P1")
            declared_p1 = True
    for key in ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz"):
        if key in data:
            operations = data[key] if isinstance(data[key], list) else [data[key]]
            require(
                ["".join(operation.lower().split()) for operation in operations] == ["x,y,z"],
                f"{key} must contain exactly one identity operation x,y,z",
            )
            declared_p1 = True
    require(declared_p1, "CIF must explicitly declare P1 or its sole identity operation")

    tags = [
        "_atom_site_label", "_atom_site_type_symbol",
        "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z",
    ]
    loops = [{tag.lower() for tag in loop} for loop in block.loops]
    atom_loops = [keys for keys in loops if set(tags) <= keys]
    require(
        len(atom_loops) == 1,
        "Expected one atom-site loop containing labels, element symbols and fractional coordinates",
    )
    labels, elements, x, y, z = (data[tag] for tag in tags)
    require(labels and len(set(labels)) == len(labels), "Site labels must be unique")
    require(all(label not in ("", ".", "?") for label in labels), "A site label is missing")
    for element in elements:
        Element(element)

    if "_atom_site_occupancy" in data:
        occupancies = data["_atom_site_occupancy"]
        require(
            "_atom_site_occupancy" in atom_loops[0]
            and isinstance(occupancies, list) and len(occupancies) == len(labels)
            and all(central_number(value) == 1 for value in occupancies),
            "Every site must have occupancy 1",
        )
    else:
        note(report, "review", "The CIF omits explicit site occupancies")
    for key in ("_atom_site_disorder_group", "_atom_site_disorder_assembly"):
        if key in data:
            require(all(value in (".", "?", "0") for value in data[key]), f"{key} declares disorder")

    coords = [[central_number(value) for value in row] for row in zip(x, y, z)]
    require(
        len(coords) == len(labels) == len(elements)
        and all(number(value) for row in coords for value in row),
        "All sites must have three finite fractional coordinates",
    )
    cell = [
        central_number(data.get(f"_cell_{tag}"))
        for tag in ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")
    ]
    require(all(number(value) for value in cell), "The six cell parameters must be finite")
    require(all(value > 0 for value in cell[:3]), "Cell lengths must be positive")
    require(all(0 < value < 180 for value in cell[3:]), "Cell angles must be between 0 and 180 degrees")
    lattice = Lattice.from_parameters(*cell)
    require(isfinite(lattice.volume) and lattice.volume > 0, "The lattice is singular or invalid")

    report["parsers"] = {}
    structure = parse_candidate(
        path, lambda candidate: CifParser(candidate).parse_structures(primitive=False)[0],
        report, "pymatgen", lambda parsed: parsed.composition.formula,
    )
    atoms = parse_candidate(path, ase_read, report, "ase", lambda parsed: parsed.get_chemical_formula())
    require(structure is not None and atoms is not None, "Pymatgen and ASE must both parse the CIF")
    require(structure.is_ordered, "Pymatgen found disordered sites")
    composition = Counter(elements)
    require(
        Counter(site.specie.symbol for site in structure) == composition
        and Counter(atoms.get_chemical_symbols()) == composition,
        "Raw CIF, Pymatgen and ASE disagree on the full-cell atom counts or species",
    )
    require(
        np.allclose(structure.lattice.parameters, cell, rtol=1e-6, atol=1e-6)
        and np.allclose(atoms.cell.cellpar(), cell, rtol=1e-6, atol=1e-6),
        "Raw CIF, Pymatgen and ASE disagree on the cell parameters",
    )
    report["composition"] = dict(sorted(composition.items()))
    reduced_cell, operation = minkowski_reduce(lattice.matrix)
    return dict(zip(labels, np.asarray(coords))), lattice.matrix, (reduced_cell, operation)


def audit_clashes(coords, lattice, reduced, cutoff, report):
    import numpy as np
    from ase.neighborlist import primitive_neighbor_list

    reduced_cell, operation = reduced
    lengths = np.linalg.norm(reduced_cell, axis=1)
    shortest = int(np.argmin(lengths))
    if lengths[shortest] < cutoff - TOLERANCE_A:
        report["self_image_clash"] = {
            "shift": operation[shortest].tolist(),
            "distance_A": round(float(lengths[shortest]), 6),
        }
        note(report, "fail", "A nonzero lattice translation is shorter than the hard separation threshold")
        return

    labels = list(coords)
    positions = np.asarray(list(coords.values())) @ lattice
    i, j, shifts, distances = primitive_neighbor_list(
        "ijSd", (True, True, True), lattice, positions, cutoff, self_interaction=False,
    )
    clashes = sorted(
        (float(distance), labels[a], labels[b], shift.tolist())
        for a, b, shift, distance in zip(i, j, shifts, distances)
        if a < b and distance < cutoff - TOLERANCE_A
    )
    report["clash_count"] = len(clashes)
    report["clashes"] = [
        {"a": a, "b": b, "shift": shift, "distance_A": round(distance, 6)}
        for distance, a, b, shift in clashes[:25]
    ]
    if clashes:
        note(report, "fail", f"{len(clashes)} periodic contact(s) fall below {cutoff:g} Å")


def audit_groups(groups, coords, report):
    require(isinstance(groups, list) and groups, "groups must be a nonempty array")
    group_ids = set()
    owners = {}
    charges = []
    for group in groups:
        group_id = group["id"]
        kind = group["kind"]
        atoms = group["atoms"]
        require(isinstance(group_id, str) and group_id and group_id not in group_ids,
                "Group IDs must be unique nonempty strings")
        require(kind in ("ligand", "metal", "guest", "ion"), f"Invalid group kind for {group_id}")
        require(isinstance(atoms, list) and atoms, f"Group {group_id} must contain atom labels")
        require(kind != "metal" or len(atoms) == 1, f"Metal group {group_id} must contain one atom")
        group_ids.add(group_id)
        for label in atoms:
            require(label in coords, f"Group {group_id} contains unknown site {label}")
            require(label not in owners, f"Site {label} is assigned to multiple groups")
            owners[label] = group
        charge = group.get("formal_charge")
        require(charge is None or integer(charge), f"Invalid formal charge on group {group_id}")
        charges.append(charge)
        if charge is None:
            note(report, "review", f"Formal charge is undeclared for group {group_id}")
    require(set(owners) == set(coords), f"Group partition omits sites: {sorted(set(coords) - set(owners))}")
    report["declared_formal_charge"] = None if None in charges else sum(charges)
    return owners


def audit_edges(edges, groups, owners, coords, lattice, report):
    import numpy as np

    require(isinstance(edges, list), "edges must be an array")
    unique = set()
    covalent = defaultdict(list)
    primary_counts = {label: 0 for label, group in owners.items() if group["kind"] == "metal"}
    report["edges"] = inspected = []
    for edge in edges:
        a, b, kind = edge["a"], edge["b"], edge["kind"]
        shift = edge["shift"]
        interval = edge["distance_A"]
        require(a in coords and b in coords, f"Unknown edge endpoint: {a}, {b}")
        require(isinstance(shift, list) and len(shift) == 3 and all(integer(v) for v in shift),
                f"Invalid lattice shift for {a}, {b}")
        require(isinstance(interval, list) and len(interval) == 2
                and all(number(v) for v in interval) and 0 < interval[0] <= interval[1],
                f"Invalid distance interval for {a}, {b}")
        shift = tuple(shift)
        require(a != b or shift != ZERO, f"Zero-shift self edge for {a}")
        key = min((a, b, shift), (b, a, negate(shift)))
        require(key not in unique, f"Duplicate periodic edge for {a}, {b}, {shift}")
        unique.add(key)
        if kind == "covalent":
            require(owners[a] is owners[b] and a not in primary_counts,
                    f"Covalent edge {a}, {b} must stay within one finite nonmetal group")
            covalent[owners[a]["id"]].append((a, b, shift))
        elif kind == "coordination":
            require(a in primary_counts or b in primary_counts,
                    f"Coordination edge {a}, {b} must touch a declared metal")
            for site in (a, b):
                if site in primary_counts:
                    primary_counts[site] += 1
        else:
            raise ValueError(f"Unknown edge kind {kind}")

        displacement = coords[b] + shift - coords[a]
        distance = float(np.linalg.norm(displacement @ lattice))
        in_range = isfinite(distance) and interval[0] - TOLERANCE_A <= distance <= interval[1] + TOLERANCE_A
        inspected.append({
            "a": a, "b": b, "shift": list(shift), "kind": kind, "distance_A": interval,
            "measured_distance_A": round(distance, 6) if isfinite(distance) else None,
            "in_range": in_range,
        })
        if not in_range:
            note(report, "fail", f"Declared {kind} edge {a} -> {b} at shift {shift} is outside its interval")

    for group in groups:
        group_id = group["id"]
        parts = list(components(group["atoms"], covalent[group_id]))
        if len(parts) != 1 or parts[0]["dimension"] != 0:
            note(report, "fail", f"Covalent graph of {group_id} must be one connected finite component")
    report["primary_coordination_counts"] = primary_counts
    report["components"] = list(components(coords, sorted(unique)))
    report["dimension"] = max(component["dimension"] for component in report["components"])


def audit(path, spec, report):
    require(isinstance(spec, dict), "Expected a JSON object")
    require(integer(spec.get("schema_version")) and spec["schema_version"] == 1, "Expected schema_version 1")
    coords, lattice, reduced = read_cif(path, report)
    cutoff = spec.get("min_separation_A", 0.65)
    require(number(cutoff) and cutoff > TOLERANCE_A, "min_separation_A must be a positive length")
    audit_clashes(coords, lattice, reduced, cutoff, report)

    composition = spec.get("composition")
    if composition is None:
        note(report, "review", "Expected full-cell composition is undeclared")
    else:
        require(isinstance(composition, dict) and composition
                and all(integer(value) and value > 0 for value in composition.values()),
                "composition must map element symbols to positive integer atom counts")
        if composition != report["composition"]:
            note(report, "fail", "Full-cell composition differs from the declaration")

    groups = spec.get("groups")
    owners = audit_groups(groups, coords, report) if groups is not None else None
    charge = spec.get("expected_charge")
    require(charge is None or integer(charge), "expected_charge must be an integer or null")
    if charge is None:
        note(report, "review", "Expected full-cell formal charge is undeclared")
    elif charge != 0:
        note(report, "review", "Expected charge is nonzero. Establish how the periodic cell is charge compensated")
    if charge is not None and report.get("declared_formal_charge") not in (None, charge):
        note(report, "fail", "Sum of group formal charges differs from the declared full-cell charge")

    edges = spec.get("edges")
    if groups is None or edges is None:
        note(report, "review", "Group partition or explicit chemistry graph is undeclared")
        return
    audit_edges(edges, groups, owners, coords, lattice, report)

    expected = spec.get("coordination")
    actual = report["primary_coordination_counts"]
    if expected is None:
        if actual:
            note(report, "review", "Expected metal coordination counts are undeclared")
    else:
        require(isinstance(expected, dict) and set(expected) <= set(actual)
                and all(integer(value) and value >= 0 for value in expected.values()),
                "coordination must map declared metal sites to nonnegative integers")
        for metal, count in actual.items():
            if metal not in expected:
                note(report, "review", f"Expected coordination is undeclared for {metal}")
            elif count != expected[metal]:
                note(report, "fail", f"Declared primary coordination of {metal} is {count}, expected {expected[metal]}")

    expected_dimension = spec.get("expected_dimension")
    if expected_dimension is None:
        note(report, "review", "Expected periodic graph dimension is undeclared")
    else:
        require(integer(expected_dimension) and 0 <= expected_dimension <= 3,
                "expected_dimension must be an integer from 0 to 3")
        if report["dimension"] != expected_dimension:
            note(report, "fail", f"Periodic graph has dimension {report['dimension']}, expected {expected_dimension}")


def unique_keys(items):
    result = {}
    for key, value in items:
        require(key not in result, f"Duplicate JSON key: {key}")
        result[key] = value
    return result


def invalid_constant(value):
    raise ValueError(f"Invalid JSON number: {value}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cif", type=Path)
    parser.add_argument("spec", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    report = {"cif": str(args.cif.resolve()), "spec": str(args.spec.resolve()), "notes": []}
    try:
        with args.out.open("x", encoding="utf-8") as output:
            cif_sha256 = None
            try:
                cif_sha256 = sha256(args.cif.read_bytes()).hexdigest()
                spec = json.loads(
                    args.spec.read_text(encoding="utf-8-sig"),
                    object_pairs_hook=unique_keys,
                    parse_constant=invalid_constant,
                )
                audit(args.cif, spec, report)
            except ModuleNotFoundError as exc:
                note(report, "review", f"Missing audit dependency: {exc}")
            except (AttributeError, IndexError, KeyError, OSError, OverflowError, RuntimeError, TypeError, ValueError) as exc:
                note(report, "fail", f"{type(exc).__name__}: {exc}")
            if cif_sha256 is not None:
                try:
                    if cif_sha256 != sha256(args.cif.read_bytes()).hexdigest():
                        note(report, "fail", "CIF changed while being audited")
                    else:
                        report["cif_sha256"] = cif_sha256
                except OSError as exc:
                    note(report, "fail", f"Could not recheck the source CIF: {exc}")
            statuses = {item["status"] for item in report["notes"]}
            report["status"] = "fail" if "fail" in statuses else "review" if statuses else "pass"
            output.write(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    except OSError as exc:
        parser.exit(2, f"Cannot write new report {args.out}: {exc}\n")
    print(f"{report['status']}: {args.out}")
    return {"pass": 0, "review": 1, "fail": 2}[report["status"]]


if __name__ == "__main__":
    sys.exit(main())
