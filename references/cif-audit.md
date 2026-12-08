# 候选 CIF 结构审计

从 skill 目录运行，需要 NumPy、Pymatgen 和 ASE。报告路径使用新文件名。

```text
python scripts/audit_candidate.py candidate.cif chemistry.json --out candidate_audit.json
```

输入是单数据块、有序、全晶胞 P1 CIF。文件应声明 P1 或明确给出唯一的恒等操作，有唯一的位点标签、元素符号、分数坐标和显式满占据。脚本用 Pymatgen 和 ASE 独立读取，与原始 CIF 位点表核对晶胞参数及元素计数。分数坐标直接取自原始位点表，用于解释晶格平移。

## 化学声明

```json
{
  "schema_version": 1,
  "composition": {"Zn": 1, "Cl": 2},
  "groups": [
    {"id": "metal01", "kind": "metal", "atoms": ["Zn1"], "formal_charge": 2},
    {"id": "ion01", "kind": "ion", "atoms": ["Cl1"], "formal_charge": -1},
    {"id": "ion02", "kind": "ion", "atoms": ["Cl2"], "formal_charge": -1}
  ],
  "edges": [
    {"a": "Zn1", "b": "Cl1", "shift": [0, 0, 0], "kind": "coordination", "distance_A": [2.0, 2.6]},
    {"a": "Zn1", "b": "Cl2", "shift": [-1, 0, 0], "kind": "coordination", "distance_A": [2.0, 2.6]}
  ],
  "coordination": {"Zn1": 2},
  "expected_dimension": 0,
  "expected_charge": 0,
  "min_separation_A": 0.65
}
```

这个简化示例只展示字段和跨晶胞边的写法。运行审计时，按相应化学证据给出键长区间和配位数。

| 字段 | 取值和含义 |
| --- | --- |
| `composition` | 全晶胞中各元素的原子数，按整数填写，含氢、客体和对离子等建模位点。 |
| `groups` | 每个位点恰属于一个组。组类型为 `metal`、`ligand`、`guest` 或 `ion`。金属组各含一个位点。每个多原子组用显式共价边连成一个有限分子或离子，可跨胞。形式电荷以电子电荷为单位，未知写 `null`。 |
| `edges` | 每条边含起点 `a`、终点 `b`、三个整数的 `shift`、类型和闭合距离区间（Å）。共价边用 `covalent`，位于同一个非金属组。主配位边用 `coordination`，至少有一个金属端点。两端为金属时，两个端点各计一次配位。 |
| `coordination` | 按金属位点标签给出预期主配位数。 |
| `expected_dimension` | 预期网络维度为 0、1、2 或 3。对每个连通分量，取闭合路径产生的净晶格平移的整数秩。全局值取最大值，报告同时列出各分量。 |
| `expected_charge` | 预期全晶胞形式电荷。中性模型写 `0`。非零值需核对周期模型的电荷补偿。 |
| `min_separation_A` | 所有原子对和周期映像适用的硬冲突阈值，默认 0.65 Å。根据化学体系另行核对较长的可疑接触。 |

距离取分数位移 `f[b] + shift - f[a]` 乘以以三个晶格向量为行的晶胞矩阵后的长度。反向描述同一条边时，交换端点并取相反的平移，声明只保留一个方向。若调整某个位点的分数坐标代表位置，应同步调整引用它的平移。长度判断采用 10⁻⁶ Å 数值容差。

## 结果判定

- `pass`（退出码 0）表示本次声明和确定性审计均通过。保留报告中的 `cif_sha256`，用于核对所审计的 CIF 文件版本。
- `review`（退出码 1）表示仍有待核实的声明、占据、电荷或缺少读取依赖。先补齐对应证据。
- `fail`（退出码 2）表示至少一项检查失败、存在输入格式错误或无法新建输出。报告列出失败原因及可取得的检查结果。

图维度、配位数和有限配体都依据显式边评估。审计依赖完整且有证据的组划分、原子清单、配位边和距离区间。将参与配位的元素全部纳入周期近邻人工复核，确认是否遗漏可疑配位并核对角度、配体构型、堆积及电荷假设。
