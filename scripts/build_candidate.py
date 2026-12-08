#!/usr/bin/env python3
"""Build one declared periodic candidate with PORMAKE and trace its atom labels."""

import argparse
from collections import Counter
from contextlib import chdir
from hashlib import file_digest
from importlib.metadata import version
import json
import logging
from pathlib import Path, PurePosixPath
import re
import shutil
from tempfile import TemporaryDirectory


PORMAKE_VERSION = "0.2.3"
STATUS = "hypothetical_geometric_candidate"


def checked_name(value):
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", value):
        raise ValueError(f"Expected a PORMAKE database identifier, got {value!r}")
    return value


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key: {key}")
        result[key] = value
    return result


def load_block(pm, db, declaration, spec_dir):
    if not isinstance(declaration, dict) or set(declaration) not in ({"db", "role"}, {"xyz", "role"}):
        raise ValueError("A building block needs exactly 'role' plus one of 'db' or 'xyz'")
    role = declaration["role"]
    if not isinstance(role, str) or not role.strip():
        raise ValueError("A building block role must be a nonempty string")
    if "db" in declaration:
        name = checked_name(declaration["db"])
        path = db.bb_dir / f"{name}.xyz"
        if not path.is_file():
            raise ValueError(f"Unknown bundled building block: {name}")
        block = pm.BuildingBlock(path)
    else:
        name = declaration["xyz"]
        if not isinstance(name, str) or "\\" in name or ":" in name:
            raise ValueError("Custom XYZ paths must use relative, forward-slash-separated paths")
        relative = PurePosixPath(name)
        path = (spec_dir / relative).resolve()
        if relative.is_absolute() or ".." in relative.parts or not path.is_relative_to(spec_dir):
            raise ValueError(f"Custom XYZ must remain under the spec directory: {name}")
        if path.suffix.lower() != ".xyz" or not path.is_file():
            raise ValueError(f"Custom XYZ file is missing or has the wrong extension: {name}")
        block = pm.BuildingBlock(path)

    symbols = block.atoms.get_chemical_symbols()
    dummy = {index for index, symbol in enumerate(symbols) if symbol == "X"}
    anchors = Counter()
    for left, right in block.bonds:
        if not (0 <= left < len(symbols) and 0 <= right < len(symbols)) or left == right:
            raise ValueError(f"Invalid bond indices in {name}")
        if left in dummy and right in dummy:
            raise ValueError(f"X connection points must bond to real atoms in {name}")
        anchors.update(index for index in (left, right) if index in dummy)
    if set(anchors) != dummy or any(count != 1 for count in anchors.values()):
        raise ValueError(f"Each X connection point must have exactly one bond to a real atom in {name}")
    return block, {**declaration, "source_sha256": digest(path)}


def assemble(pm, db, topology, spec, spec_dir):
    node_types = {int(i): str(topology.get_node_type(i)) for i in topology.node_indices}
    edge_types = {int(i): ",".join(map(str, topology.get_edge_type(i))) for i in topology.edge_indices}
    overrides = spec.get("slot_overrides", {})
    for field, types in (("node_bbs", node_types), ("edge_bbs", edge_types)):
        expected = set(types.values())
        actual = spec[field]
        if not isinstance(actual, dict) or set(actual) != expected:
            raise ValueError(f"{field} must declare exactly these type keys: {', '.join(sorted(expected))}")
    valid_slots = {str(i) for i in node_types.keys() | edge_types.keys()}
    if not isinstance(overrides, dict) or set(overrides) - valid_slots:
        raise ValueError("slot_overrides must use actual topology slot indices as keys")

    node_defaults = {k: load_block(pm, db, v, spec_dir) for k, v in spec["node_bbs"].items()}
    edge_defaults = {k: load_block(pm, db, v, spec_dir) if v is not None else (None, None)
                     for k, v in spec["edge_bbs"].items()}
    builder = pm.Builder()
    bbs = builder.make_bbs_by_type(
        topology=topology,
        node_bbs={int(key): entry[0] for key, entry in node_defaults.items()},
        edge_bbs={tuple(map(int, key.split(","))): entry[0] for key, entry in edge_defaults.items()},
    )
    records = {}
    for slot, slot_type in sorted((node_types | edge_types).items()):
        is_node = slot in node_types
        override = str(slot) in overrides
        if override:
            item = overrides[str(slot)]
            bbs[slot], source = load_block(pm, db, item, spec_dir) if item is not None else (None, None)
        else:
            defaults = node_defaults if is_node else edge_defaults
            source = defaults[slot_type][1]
        block = bbs[slot]
        expected_count = int(topology.cn[slot]) if is_node else 2
        if (block is None and is_node) or (block is not None and block.n_connection_points != expected_count):
            raise ValueError(f"Slot {slot} (type {slot_type}) requires a block with {expected_count} connection points")
        records[slot] = {"kind": "node" if is_node else "edge", "type": slot_type,
                         "override": override, "block": source}

    model = builder.build(topology=topology, bbs=bbs)
    symbols = []
    atom_map = {}
    for slot, placed in enumerate(model.info["located_bbs"]):
        if placed is None:
            continue
        source_symbols = bbs[slot].atoms.get_chemical_symbols()
        if source_symbols != placed.atoms.get_chemical_symbols():
            raise ValueError(f"PORMAKE changed atom order within slot {slot}")
        for source_index, symbol in enumerate(source_symbols):
            if symbol != "X":
                atom_map[f"{symbol}{len(symbols)}"] = {"slot": slot, "xyz_atom_index": source_index}
                symbols.append(symbol)
    if not symbols or symbols != model.atoms.get_chemical_symbols():
        raise ValueError("PORMAKE output order did not match the source slot trace")
    return model, records, atom_map


def mark_ordered_cif(content, atom_map):
    lines = content.splitlines()
    try:
        header = lines.index(b"_atom_site_label")
    except ValueError as exc:
        raise ValueError("PORMAKE did not write an atom-site loop") from exc
    first = header
    while first < len(lines) and lines[first].startswith(b"_atom_site_"):
        first += 1
    # PORMAKE v0.2.3 follows the site-coordinate tags with its partial-charge tag.
    if first < len(lines) and lines[first] == b"_atom_type_partial_charge":
        first += 1
    tags = lines[header:first]
    if b"_atom_site_fract_x" not in tags or b"_atom_site_occupancy" in tags:
        raise ValueError("Unexpected PORMAKE atom-site columns")
    stop = first + len(atom_map)
    rows = lines[first:stop]
    expected_labels = [label.encode("ascii") for label in atom_map]
    tokens = [row.split() for row in rows]
    if any(len(fields) != len(tags) for fields in tokens) or [fields[0] for fields in tokens] != expected_labels:
        raise ValueError("PORMAKE CIF atom rows did not match the label trace")
    lines[first:stop] = [b"_atom_site_occupancy", *(row + b" 1" for row in rows)]
    return f"# Model status: {STATUS}\n".encode() + b"\n".join(lines) + b"\n"


def run(args, stage):
    if version("pormake") != PORMAKE_VERSION:
        raise ValueError(f"Install pormake=={PORMAKE_VERSION} in an isolated environment")
    import pormake as pm

    db = pm.Database()
    spec = None
    if args.spec:
        spec = json.loads(args.spec.read_text(encoding="utf-8-sig"), object_pairs_hook=unique_object)
        required = {"schema_version", "topology", "node_bbs", "edge_bbs"}
        if (not isinstance(spec, dict) or not required <= set(spec)
                or set(spec) - required - {"slot_overrides"}
                or type(spec["schema_version"]) is not int or spec["schema_version"] != 1):
            raise ValueError("Expected schema_version 1, topology, node_bbs, edge_bbs and optional slot_overrides")
    name = checked_name(args.describe if spec is None else spec["topology"])
    topo_path = db.topo_dir / f"{name}.cgd"
    if not topo_path.is_file():
        raise ValueError(f"Unknown bundled topology: {name}")
    topology = pm.Topology(topo_path)  # Parse the CGD directly, without reading or writing pickle caches.
    if spec is None:
        topology.describe(slot_info=True)
        return

    model, slots, atoms = assemble(pm, db, topology, spec, args.spec.parent)
    cif = stage / "candidate.cif"
    model.write_cif(cif)
    # Check file existence as the upstream writer can log failures without propagating them.
    cif.write_bytes(mark_ordered_cif(cif.read_bytes(), atoms))
    provenance = {
        "model_status": STATUS,
        "builder": f"pormake {PORMAKE_VERSION}",
        "input_sha256": digest(args.spec),
        "topology_cgd_sha256": digest(topo_path),
        "cif_sha256": digest(cif),
        "spec": spec,
        "slots": slots,
        "atom_map": atoms,
        "fit": {key: float(model.info[key]) for key in ("relax_obj", "max_rmsd", "mean_rmsd")},
    }
    (stage / "candidate.provenance.json").write_text(
        json.dumps(provenance, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf-8"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--spec", type=Path, help="Version 1 JSON build specification")
    action.add_argument("--describe", metavar="NET", help="Print slots and types for a bundled net")
    parser.add_argument("--out-dir", type=Path, help="New dedicated output directory, required with --spec")
    args = parser.parse_args()
    if bool(args.spec) != bool(args.out_dir):
        parser.error("--spec and --out-dir must be used together")
    if args.spec:
        args.spec = args.spec.resolve()
        args.out_dir = args.out_dir.absolute()
        if args.out_dir.exists() or args.out_dir.is_symlink() or not args.out_dir.parent.is_dir():
            parser.error("--out-dir must be a new directory under an existing parent")
    try:
        with TemporaryDirectory(prefix="coordination-build-") as temp:
            stage = Path(temp)
            with chdir(stage):  # PORMAKE opens runtime.log upon import.
                try:
                    run(args, stage)
                finally:
                    for handler in logging.getLogger("unique_logger").handlers[:]:
                        if isinstance(handler, logging.FileHandler) and Path(handler.baseFilename) == stage / "runtime.log":
                            handler.close()
                            logging.getLogger("unique_logger").removeHandler(handler)
            if args.out_dir:
                args.out_dir.mkdir()  # Atomically reserve an unoccupied directory, including on POSIX.
                for filename in ("candidate.cif", "candidate.provenance.json", "runtime.log"):
                    with (stage / filename).open("rb") as src, (args.out_dir / filename).open("xb") as dst:
                        shutil.copyfileobj(src, dst)
                print(args.out_dir / "candidate.cif")
    except Exception as exc:
        if isinstance(exc, ImportError):
            parser.exit(1, f"PORMAKE backend unavailable. Install pormake=={PORMAKE_VERSION} in an isolated environment. {exc}\n")
        parser.exit(1, f"Build failed: {exc}\n")


if __name__ == "__main__":
    main()
