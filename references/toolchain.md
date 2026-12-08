# 工具与候选交付

## 运行环境

用 Python 3.11 或更新版本。排序、实验选择和出表只用标准库。完整 CIF 审计用 NumPy、Pymatgen 和 ASE。建议使用现有科学环境或单独建立虚拟环境。Windows 可在原生 Python 或 WSL 中运行，跨 Windows 和 WSL 时先用 `wslpath` 转换工作目录和技能路径。

在 Bash 中将 `study` 设为当前运行环境里包含 `SKILL.md` 的目录，将下列命令的 `python` 指向准备好的解释器。PowerShell 使用 `$study` 表示同一位置。装配可选 [PORMAKE](cif-build.md)，构象可选 RDKit，孔道可选下文的工具。缺少某项工具时交付已完成的证据核对和设计稿，注明坐标或孔道未计算。

```bash
python -m pip install numpy pymatgen ase
python "$study/scripts/audit_candidate.py" --help
```

## 配体、周期结构、packing

- MOL/SDF/MOL2 身份核对和参考构象复用同级 `solve-single-crystal/scripts/prepare_ligand.py`，用 `--help` 核对参数。SMILES 可由 RDKit 无歧义解析成 MOL/SDF 再交接；保留标准 SMILES/立体化学及类型标记，额外质子化状态单独建模。
- `clean-cif` 用于实验参考 CIF 的只读检查及有根据的有序派生。候选审计直接用 Pymatgen 与 ASE 交叉读入，不要求另装 `clean-cif`。若本机可调用 `structure-files` 或 `pxrd-chemistry-refine`，用来独立审查金属近邻和完整配体。推断键、PORMAKE 距离估算、显示软件自动成键，需要与候选声明对照。
- 对有独立声明的模型，先完整审计原候选，再用 `--final-audit` 在同一次导出中验证受保护字段和最终周期键，生成绑定新字节的审计。若晶胞、位点、坐标、占据或其他受保护字段改变，针对最终 CIF 另跑完整审计。最终排序引用绑定最终文件的审计。原始实验 CIF 原样留档，另存有序派生模型再使用这些命令。

```bash
python "$study/scripts/audit_candidate.py" candidate.cif chemistry.json --out candidate.audit.json
python "$study/scripts/export_candidate_cif.py" candidate.cif candidate.audit.json --out candidate_preview.cif --final-audit candidate_preview.audit.json
```

用 Mercury 的 Packing/Slicing 或 VESTA 的 Boundary 展开至少相邻晶胞。最终 CIF 中的键表带 P1 周期平移。个别查看器会按自己的距离规则另行推断成键，以审计报告中特定原子和特定晶胞像的配位边交叉核对。可选 `mof-blender` 输出局部配位图或框架图。按 [CCDC 堆积说明](https://www.ccdc.cam.ac.uk/media/Documentation/ADC504EF-C559-4AE0-85A8-25348A94591B/Mercury2022_3_UserGuide.pdf#page=118) 调整显示范围。

## Void 和连续孔道

有合理堆积、组分和客体模型时，调用 `crystal-pore-blender` 的数值程序。对于已满足堆积条件的致密相也记录是否存在贯通孔。模型带人为隔开链或层的周期留白时，只标注为配位连接模型。数值计算无需 Blender，渲染可另外配置。

```bash
python -m pip install crystal-pore-blender
python -m crystal_pore_blender doctor
python -m crystal_pore_blender init --cif candidate_preview.cif --out pore.json
python -m crystal_pore_blender compute --job pore.json --out pore_calc
```

- 从工具的 JSON 结果提取探针、半径模型、网格、几何体积分数和周期贯通维度。默认的球形 1.2 Å 只作几何起点，按拟议客体选择和说明探针。比较临界孔口时用第二个更细网格确认连通性，定量瓶颈孔径可另用 Zeo++ 或 Mercury Pore Analyser。记录是否实际运行。对无贯通候选，若有必要再以包含孤立空腔的定义计算，区分这两种结果。
- 仅在有来源支持时另建脱客体模型。明确配位溶剂/对离子、缺失客体、不确定的无序处理，分别记录假设。静态脱客体孔道和活化后实际孔道属于不同状态。
- 要导出孔表面时按同级技能用 `display --job pore.json --calculation pore_calc --out pore_view`，确认该定义下有可显示的连通分量。最终 CIF 本身可提供给 Mercury/Pore Analyser。OBJ 等由孔道计算生成的网格作为可选附件。
- 有粉末谱再用 PorousXRD 或 `pxrd-chemistry-refine` 对比已审计的候选；先核对相态、客体、仪器波长、角度范围和合理的竞争相。单晶证据通过现有解算流程确认，原始衍射数据只读。

来源：[crystal-pore-blender](https://github.com/owenxyzhang-seseTJ/crystal-pore-blender) · [PorousXRD](https://github.com/owenxyzhang-seseTJ/PorousXRD) · [structure-files](https://github.com/owenxyzhang-seseTJ/structure-files) · [CCDC Pore Analyser](https://www.ccdc.cam.ac.uk/media/Analysing_Porous_Materials.pdf)
