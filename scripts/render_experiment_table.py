"""Render a traceable experimental plan as a Markdown table."""

import argparse
from decimal import Decimal
import json
from pathlib import Path, PureWindowsPath
import re
from urllib.parse import quote

from rank_candidates import assess, read_json


ROLES = {"metal": "金属源", "ligand": "配体", "additive": "添加剂"}
STATUS = {"reused": "复用", "proposed": "拟设", "missing": "缺失"}
EMPTY = "—"
HEADERS = (
    "实验 ID", "候选 ID", "候选名称", "CIF 与模型", "试剂与用量",
    "液体加料", "初始金属浓度", "金属中心／配体／添加剂",
    "温度与保温", "装置／热程序／冷却", "判别结果与后续分支", "表格状态",
)


def markdown(text):
    text = " ".join(str(text).split())
    return re.sub(r"([\\\x60*_\[\]{}<>()#+.!|~&])", r"\\\1", text)


def display_number(number, computed=False):
    if computed:
        number = Decimal(format(number, ".6g"))
    if number and not -6 <= number.adjusted() <= 8:
        return format(number.normalize(), "E")
    return format(number.normalize(), "f")


def positive(value):
    return isinstance(value, Decimal) and value.is_finite() and value > 0


def text_value(value):
    return isinstance(value, str) and bool(value.strip())


def read_id(record, key):
    value = record.get(key)
    if value is not None and not text_value(value):
        raise ValueError(f"{key} must be a non-empty string or null")
    return value


class Experiment:
    def __init__(self, record, out_dir, ranked=None, ranking_path=None):
        self.record = record
        self.out_dir = out_dir
        self.ranked = ranked
        self.ranking_path = ranking_path
        self.issues = []
        self.evidence = []

    def read(self, record, key, label, check=text_value, required=True):
        field = record.get(key)
        if field is None:
            if required:
                self.issues.append(f"{label}待补")
            return None
        if not isinstance(field, dict):
            raise ValueError(f"{key} must be a field object or null")
        status = field.get("status")
        if not isinstance(status, str) or status not in STATUS:
            raise ValueError(f"{key}.status must be reused, proposed, or missing")
        source = field.get("source")
        if source is not None and not text_value(source):
            raise ValueError(f"{key}.source must be a non-empty string or null")
        value = field.get("value")
        fixed = field.get("fixed", False)
        if not isinstance(fixed, bool):
            raise ValueError(f"{key}.fixed must be a boolean")
        if status == "missing":
            if value is not None or fixed:
                raise ValueError(f"{key}: a missing field cannot have a value or be fixed")
            if required:
                self.issues.append(f"{label}待补")
        elif not check(value):
            raise ValueError(f"{key}.value is invalid")
        elif source is None:
            self.issues.append(f"{label}来源待补")
        state = STATUS[status] + ("、固定" if fixed else "")
        self.evidence.append((label, state, source or "待补"))
        return value

    def items(self, key):
        items = self.record.get(key)
        if items is None:
            return []
        if not isinstance(items, list) or any(not isinstance(item, dict) for item in items):
            raise ValueError(f"{key} must be an array of objects or null")
        return items

    def liquids(self):
        descriptions = []
        volumes = []
        charges = {}
        for i, item in enumerate(self.items("liquids"), 1):
            label = f"液体 {i}"
            charge_id = read_id(item, "charge_id")
            if charge_id in charges:
                raise ValueError(f"duplicate liquid charge_id: {charge_id}")
            identity = self.read(item, "identity", f"{label}身份")
            volume = self.read(item, "ml", f"{label}体积", positive)
            if charge_id is not None:
                charges[charge_id] = volume
            description = markdown(identity) if identity else EMPTY
            if charge_id:
                description += f" [{markdown(charge_id)}]"
            description += f" {display_number(volume)} mL" if volume else f" {EMPTY} mL"
            descriptions.append(description)
            if volume is not None:
                volumes.append(volume)
        explicit = self.read(self.record, "total_volume_ml", "明确总体积", positive, False)
        known = sum(volumes, Decimal(0))
        if explicit is not None:
            tolerance = explicit * Decimal("0.01")
            if known > explicit + tolerance:
                raise ValueError("listed liquid volumes exceed total_volume_ml by more than 1%")
            if descriptions and len(volumes) == len(descriptions) and abs(known - explicit) > tolerance:
                raise ValueError("total_volume_ml differs from the sum of listed volumes by more than 1%")
            total = explicit
            basis = "明确给定"
        else:
            total = known if descriptions and len(volumes) == len(descriptions) else None
            basis = "各次液体加料之和"
        if not descriptions:
            self.issues.append("各次液体加料身份和体积待补")
        if total is None:
            self.issues.append("液体总体积待补")
        total_text = f"{display_number(total, True)} mL（{basis}）" if total else EMPTY
        return "<br>".join([*descriptions, f"合计 {total_text}"]), total, charges

    def reagents(self, charges):
        descriptions = []
        totals = dict.fromkeys(ROLES, Decimal(0))
        incomplete = set()
        ligands = {}
        roles_seen = set()
        stock_solutes = set()
        absent = self.read(
            self.record, "absent_roles", "有意省略的角色",
            lambda value: isinstance(value, list) and all(isinstance(role, str) and role in ROLES for role in value)
            and len(set(value)) == len(value),
            required=False,
        ) or []
        items = self.items("reagents")
        for i, item in enumerate(items, 1):
            label = f"试剂 {i}"
            name = self.read(item, "identity", f"{label}身份")
            role = item.get("role")
            if role is None:
                self.issues.append(f"{label}角色待补")
                incomplete.update(ROLES)
            elif not isinstance(role, str) or role not in ROLES:
                raise ValueError(f"{label}.role must be metal, ligand, or additive")
            else:
                roles_seen.add(role)
            mmol = self.read(item, "mmol", f"{label}物质的量", positive)
            molar_mass = self.read(item, "molar_mass_g_mol", f"{label}摩尔质量", positive, False)
            mg = self.read(item, "mg", f"{label}质量", positive, False)
            supplied_mg = mg is not None
            is_stock = item.get("stock_id") is not None or item.get("stock_concentration_mol_L") is not None
            stock_id = self.read(item, "stock_id", f"{label}储备液加料 ID", required=is_stock)
            stock_conc = self.read(
                item, "stock_concentration_mol_L", f"{label}储备液浓度", positive, required=is_stock,
            )
            if stock_id is not None:
                if stock_id not in charges:
                    self.issues.append(f"{label}对应液体加料待补")
                if name is not None:
                    solute = (stock_id, name.strip())
                    if solute in stock_solutes:
                        raise ValueError(f"{label}: duplicate solute identity for the same stock charge")
                    stock_solutes.add(solute)
                aliquot = charges.get(stock_id)
                if aliquot is not None and stock_conc is not None and mmol is not None:
                    stock_mmol = stock_conc * aliquot
                    if abs(mmol - stock_mmol) > stock_mmol * Decimal("0.01"):
                        raise ValueError(f"{label}.mmol differs from stock concentration times aliquot volume by more than 1%")
            calculated = mmol * molar_mass if mmol is not None and molar_mass is not None else None
            if mg is not None and calculated is not None and abs(mg - calculated) > calculated * Decimal("0.01"):
                raise ValueError(f"{label}.mg differs from mmol times molar mass by more than 1%")
            if mg is None:
                mg = calculated
            if mg is None and not is_stock:
                self.issues.append(f"{label}称量质量待补")
            if role == "metal":
                atoms = self.read(
                    item, "metal_atoms_per_unit", f"{label}每化学式单元金属数",
                    lambda value: positive(value) and value == value.to_integral_value(),
                )
                amount = mmol * atoms if mmol is not None and atoms is not None else None
            else:
                amount = mmol
            component_label = None
            if role == "ligand":
                component_label = self.read(item, "component_label", f"{label}配体组分标识", required=False)
                component = component_label or name
                if component is not None:
                    key = component.strip()
                    ligands[key] = ligands.get(key, Decimal(0)) + (amount or Decimal(0))
            if role is not None:
                if amount is None:
                    incomplete.add(role)
                else:
                    totals[role] += amount
            description = [markdown(name) if name else EMPTY, ROLES.get(role, "角色待补")]
            description.append(f"{display_number(mmol)} mmol" if mmol else f"{EMPTY} mmol")
            if component_label is not None:
                description.append(f"配体组分 {markdown(component_label)}")
            if role == "metal" and amount is not None:
                description.append(f"{display_number(amount, True)} mmol 金属中心")
            if mg is not None:
                mass_label = "溶质折算质量" if is_stock else "称量质量"
                computed_label = "，计算" if not supplied_mg else ""
                description.append(f"{display_number(mg, not supplied_mg)} mg（{mass_label}{computed_label}）")
            if stock_id is not None:
                description.append(f"由液体加料 {markdown(stock_id)} 引入")
            if stock_conc is not None:
                description.append(f"储备液 {display_number(stock_conc)} mol/L")
            descriptions.append(" · ".join(description))
        if roles_seen.intersection(absent):
            raise ValueError("absent_roles conflicts with a reagent role")
        for role, label in ROLES.items():
            if role in absent:
                descriptions.append(f"有意省略{label}")
            elif role not in roles_seen:
                self.issues.append(f"{label}待补，或明确有意省略")
                incomplete.add(role)
        if self.record.get("reagents") is None:
            incomplete.update(ROLES)
            self.issues.append("试剂清单待补")
        for role in incomplete:
            totals[role] = None
        return "<br>".join(descriptions) or EMPTY, totals, ligands

    def model(self):
        model = self.read(self.record, "model", "模型描述")
        cif = self.read(self.record, "cif", "CIF 路径", required=False)
        context = self.read(self.record, "cif_context", "CIF 状态说明", required=cif is None)
        if self.ranked is not None:
            status = self.ranked["status"]
            if status == "exclude":
                raise ValueError("candidate is excluded by its current CIF audit")
            if status == "eligible" and cif is None:
                raise ValueError("eligible candidate requires its audited CIF path in the experiment")
            if status == "hold" and (cif is not None or context is None):
                raise ValueError("hold candidate requires cif_context and cannot link a CIF")
            self.evidence.append(("候选审计状态", "验收通过" if status == "eligible" else "暂缓",
                                  f"{self.ranking_path.name} · {self.ranked['id']}"))
        parts = []
        if cif:
            relative = PureWindowsPath(cif)
            if relative.drive or relative.root or Path(cif).suffix.lower() != ".cif" or "\\" in cif or ":" in cif:
                raise ValueError("cif.value must be a relative .cif path using forward slashes")
            if self.ranked is not None:
                expected = (self.ranking_path.parent / self.ranked["cif"]).resolve()
                if (self.out_dir / cif).resolve() != expected:
                    raise ValueError("experiment CIF path does not match the registered eligible CIF")
            if not (self.out_dir / cif).is_file():
                self.issues.append("CIF 链接目标待核对")
            # Percent-encode URL syntax while preserving the relative path.
            parts.append(f"[CIF]({quote(cif, safe='/')})")
        if self.ranked is not None:
            if self.ranked["status"] == "hold":
                parts.append("待构建或验收 CIF")
            elif self.ranked.get("model_scope") == "connectivity_only":
                parts.append("配位连接模型 · 堆积与孔道待验证")
        parts.extend(markdown(part) for part in (model, context) if part)
        return "<br>".join(parts) or EMPTY

    def render(self):
        experiment_id = read_id(self.record, "experiment_id")
        candidate_id = read_id(self.record, "candidate_id")
        if experiment_id is None:
            self.issues.append("实验 ID 待补")
        if candidate_id is None:
            self.issues.append("候选 ID 待补")
        name = self.read(self.record, "candidate_name", "候选名称")
        model = self.model()
        liquids, total_volume, charges = self.liquids()
        reagents, totals, ligands = self.reagents(charges)
        metal = totals["metal"]
        concentration = display_number(metal * 1000 / total_volume, True) if metal is not None and total_volume else None
        ligand_total = totals["ligand"]
        additive_total = totals["additive"]
        complete_ligands = bool(ligands) and sum(ligands.values()) == ligand_total
        composition = []
        if metal and complete_ligands:
            labels = "∶".join(["金属中心", *map(markdown, ligands)])
            parts = "∶".join(["1", *(display_number(value / metal, True) for value in ligands.values())])
            composition.append(f"{labels} = {parts}")
        elif any(value is not None for value in totals.values()) or any(ligands.values()):
            if metal is not None:
                composition.append(f"金属中心 {display_number(metal, True)} mmol")
            for label, amount in ligands.items():
                amount_text = f"{display_number(amount, True)} mmol" if amount else "用量待补"
                if amount and ligand_total is None:
                    amount_text = f"已知投料 {amount_text}"
                composition.append(f"{markdown(label)} {amount_text}")
            if not complete_ligands and ligand_total is not None:
                composition.append(f"配体合计 {display_number(ligand_total, True)} mmol")
        if additive_total is not None:
            composition.append(f"添加剂合计 {display_number(additive_total, True)} mmol")

        temperature = self.read(
            self.record, "temperature_c", "反应温度",
            lambda value: isinstance(value, Decimal) and value.is_finite() and value >= Decimal("-273.15"),
        )
        dwell = self.read(
            self.record, "dwell_h", "保温时间",
            lambda value: isinstance(value, Decimal) and value.is_finite() and value >= 0,
        )
        thermal = (
            f"{display_number(temperature) if temperature is not None else EMPTY} °C"
            f"<br>{display_number(dwell) if dwell is not None else EMPTY} h"
        )
        setup = []
        for key, label in (("setup", "装置"), ("thermal_program", "热程序"), ("cooling", "冷却")):
            value = self.read(self.record, key, label, required=False)
            if value is not None:
                setup.append(f"{label} {markdown(value)}")
        outcome = self.read(self.record, "discriminating_outcome", "判别观察")
        branch = self.read(self.record, "branch", "结果分支")
        decision = "<br>".join(markdown(value) if value else EMPTY for value in (outcome, branch))
        status = "草案｜" + markdown("、".join(self.issues)) if self.issues else "字段齐备"
        return (
            markdown(experiment_id) if experiment_id else EMPTY,
            markdown(candidate_id) if candidate_id else EMPTY,
            markdown(name) if name else EMPTY,
            model, reagents, liquids,
            f"{concentration} mmol/L" if concentration is not None else EMPTY,
            "<br>".join(composition) or EMPTY, thermal, "<br>".join(setup) or EMPTY, decision, status,
        )


def row(cells):
    return "| " + " | ".join(cells) + " |"


def read_ranking(path):
    ranking = read_json(path)
    if not isinstance(ranking, dict) or type(ranking.get("schema_version")) is not int or ranking["schema_version"] != 1:
        raise ValueError("expected a candidate ranking with schema_version 1")
    systems = ranking.get("systems")
    if not isinstance(systems, dict) or not systems:
        raise ValueError("ranking.systems must be a non-empty object")
    by_id = {}
    for system, records in systems.items():
        if not text_value(system) or not isinstance(records, list) or not records:
            raise ValueError("each ranking system must have a non-empty candidate array")
        for record in records:
            if not isinstance(record, dict):
                raise ValueError("each ranked candidate must be an object")
            candidate_id = read_id(record, "id")
            if candidate_id is None or candidate_id in by_id:
                raise ValueError(f"missing or duplicate ranked candidate id: {candidate_id}")
            if system != record.get("system"):
                raise ValueError(f"{candidate_id}: candidate is listed under a different system")
            by_id[candidate_id] = record
    return by_id


def render(data, out_dir, ranking_path=None):
    records = data.get("experiments") if isinstance(data, dict) else None
    if not isinstance(records, list) or not records:
        raise ValueError("experiments must be a non-empty array of objects")
    table = ["# 单晶培养实验表", "", row(HEADERS), row(["---"] * len(HEADERS))]
    evidence = ["", "## 字段来源与设定依据", "", row(("实验 ID", "状态", "字段", "来源或依据")),
                row(("---", "---", "---", "---"))]
    seen = set()
    rankings = read_ranking(ranking_path) if ranking_path is not None else None
    checked = {}
    for i, record in enumerate(records, 1):
        if not isinstance(record, dict):
            raise ValueError(f"experiments[{i - 1}] must be an object")
        experiment_id = read_id(record, "experiment_id")
        if experiment_id in seen:
            raise ValueError(f"duplicate experiment_id: {experiment_id}")
        if experiment_id is not None:
            seen.add(experiment_id)
        try:
            ranked = None
            if rankings is not None:
                candidate_id = read_id(record, "candidate_id")
                if candidate_id not in rankings:
                    raise ValueError(f"unregistered candidate_id: {candidate_id}")
                ranked = rankings[candidate_id]
                system = read_id(record, "system")
                if system is not None and system != ranked["system"]:
                    raise ValueError("experiment system does not match the registered candidate system")
                if candidate_id not in checked:
                    current = assess(ranked, ranking_path.parent)
                    if ranked.get("status") != current["status"]:
                        raise ValueError("ranking status is stale; regenerate the candidate ranking")
                    checked[candidate_id] = current
                ranked = checked[candidate_id]
            experiment = Experiment(record, out_dir, ranked, ranking_path)
            table.append(row(experiment.render()))
        except ValueError as error:
            raise ValueError(f"experiment {experiment_id or i}: {error}") from error
        grouped = {}
        for label, status, source in experiment.evidence:
            grouped.setdefault((status, source), []).append(label)
        evidence_id = experiment_id or f"第 {i} 行（ID 待补）"
        for (status, source), labels in grouped.items():
            evidence.append(row(map(markdown, (evidence_id, status, "、".join(labels), source))))
    return "\n".join(table + evidence) + "\n"


def reject_constant(value):
    raise ValueError(f"JSON number {value} is not finite")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--ranking", type=Path, help="candidate ranking beside the original candidate manifest")
    args = parser.parse_args()
    try:
        with args.plan.open(encoding="utf-8-sig") as source:
            data = json.load(source, parse_float=Decimal, parse_int=Decimal, parse_constant=reject_constant)
        ranking_path = args.ranking.resolve() if args.ranking is not None else None
        content = render(data, args.out.resolve().parent, ranking_path)
        with args.out.open("x", encoding="utf-8", newline="\n") as output:
            output.write(content)
    except (OSError, ValueError, ArithmeticError) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
