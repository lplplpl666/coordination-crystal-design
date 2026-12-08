# CIF 来源与候选模型构建

## 已发表结构

- 优先取得论文关联的作者原始 CIF、补充信息或结构数据库条目。记录 DOI、沉积号、相态、实验条件、下载来源与原始 CIF 的 SHA-256。核对同名材料的金属、两类配体、客体和测量状态是否与请求一致。
- 把原始 CIF 作为只读输入。需要完整晶胞时，按 `clean-cif` 工作流先检查原始对称性、占位和无序，再另存有明确变换记录的 P1 派生文件。保留对称操作、源标签至新标签的映射及每次重包裹的整数平移。保留部分占位与无序原件，只有在需要有序模型且能解释选择依据时才构造另存的代表性构型。
- 若借用已发表结构推断邻近候选，先从来源确认节点、桥接方式、网络维数、配体在网络中的角色和明确的位点对应。为替换后的模型重新声明电荷、化学键及预期组成，使用适用的网和节点/连接体重新装配。把原结构 DOI 或沉积号记录为模板来源，给派生候选独立编号。若找不到可核验的对应拓扑或无法定义装配位点，只保留设计假设。

## PORMAKE 装配

`scripts/build_candidate.py` 接受用户选定的 PORMAKE 内置网名和明确的构件分配。优先检查节点各连接向量与配位几何、连接体端点方向、质子化、金属价态、反离子和目标维数。多连接度有机配体可作为拓扑节点，二连接端基可作为边连接体。含终端配体的节点须在其 XYZ 中显式包含终端组分。两类配体共用同一网位类型时，用逐位覆盖声明各自的位置和比例。无序及统计混合需要另建并追踪各有序代表构型。

### 环境和调用

PORMAKE 是装配入口的可选依赖。先按 [工具链](toolchain.md) 准备 Python 环境，然后安装该后端。使用 Windows 时可在 WSL 内运行。

```bash
python -m pip install 'pormake==0.2.3'
python "$study/scripts/build_candidate.py" --describe NET
python "$study/scripts/build_candidate.py" --spec build.json --out-dir proposed_v1
```

`--describe` 输出节点类型、边类型和槽位索引。`--out-dir` 指定现有父目录下的新目录。PORMAKE 在临时目录执行装配，成功后向指定的新目录发布 `candidate.cif`、`candidate.provenance.json` 和 `runtime.log`。来源记录包含输入、构件与输出哈希、逐位角色、输出标签追踪和拟合量。

### JSON 合同

以下只演示字段与索引写法。`NET`、`METAL_CLUSTER`、类型键和槽位编号须换成实际声明。

```json
{
  "schema_version": 1,
  "topology": "NET",
  "node_bbs": {
    "0": {"db": "METAL_CLUSTER", "role": "metal_node"},
    "1": {"xyz": "blocks/linker_a.xyz", "role": "ligand_A"}
  },
  "edge_bbs": {
    "0,1": {"xyz": "blocks/linker_b.xyz", "role": "ligand_B"}
  },
  "slot_overrides": {
    "17": {"xyz": "blocks/linker_b_variant.xyz", "role": "ligand_B"}
  }
}
```

- `node_bbs` 和 `edge_bbs` 的键覆盖各自的全部实际类型。边类型用升序节点类型对（例如 `"0,1"`），无需连接体的边写 `null`，由 PORMAKE 直接连接两端构件。逐位覆盖使用 `--describe` 返回的全局槽位编号。边槽位可以用 `null` 覆盖为直连。
- 每个构件声明有一个 `role` 和一个 `db` 或 `xyz`。内置构件使用其数据库文件名的主干。自定义 XYZ 放在 JSON 所在目录或其子目录，采用 `/` 相对路径，保留源文件。
- 自定义 XYZ 使用 PORMAKE 扩展格式。首行原子数，第二行注释，随后写元素和 Å 坐标，可附部分电荷。用 `X` 标记装配点，在原子部分之后记录零起点的 `i j bond_type` 键行，明确每个 `X` 连向的唯一真实原子，并列出其余构件化学键。核对每一节点槽位的 `X` 数等于拓扑连接度，每一边构件有两个 `X`。XYZ 部分电荷与正式电荷分别记录。

### 审计交接

- CIF 的 `hypothetical_geometric_candidate` 状态随交付保留。装配得出的有序位点显式写入占位率 1，沿用 PORMAKE 的坐标、标签和原子顺序。PORMAKE 拟合量只衡量装配几何。几何装配可以对拟合较差的构件尝试镜像，应按输入手性逐位检查。
- `candidate.provenance.json` 中 `atom_map` 的键是 CIF 标签（元素符号和零起点输出行号），值是全局槽位及源构件的零起点原子行号。可以用它据实声明配体、节点内金属或内含配体各自所属的原子组。若之后清洗、重标或扩胞，须复核标签映射并更新审计规格。
- 按源化学定义、几何和位点对应独立声明组成、形式电荷、分组、连接、配位数及维数。对每条跨胞键，审计 `shift` 以 `f[b] + shift - f[a]` 为约定。PORMAKE 的 CIF 写出器使用最短镜像估计成键偏移，应对照预期连接拓扑逐条核实，特别是一个原子对有多个周期像、或最短镜像不是预期连接的情况。拟合 RMSD、部分电荷和默认键型不能单独作为审计声明的依据。
- 确认配位化学、分子完整性和预期周期连通性，检查近接触、配位几何、荷电组分和两类配体的实际占位。对需要独立客体或反离子的模型，需要另行生成有来源记录的新模型并审计其全部原子。后端成功写出 CIF 只完成模型生成。

上游依据：[PORMAKE v0.2.3 文档与源码](https://github.com/Sangwon91/PORMAKE/tree/v0.2.3)、[PyPI 发行记录](https://pypi.org/project/pormake/0.2.3/)。
