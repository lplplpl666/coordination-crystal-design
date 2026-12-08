# 配位单晶设计 · Coordination Crystal Design

Codex 技能 `coordination-crystal-design` · **v0.3.0**

给出金属／可用盐和通常一到两种配体，输出有文献来源的候选相、竞争相、通过检查的候选 CIF，以及可区分结构的首轮实验表。表格包含分项摩尔比、浓度、加料、温度、时间和判相方法。面向配位晶体与 MOF。结构模型、实测结构及公开先例有各自的状态和来源。

## 安装

把公开仓库克隆到 Codex 的用户技能目录。每个系统选择对应命令。

macOS、Linux 或 WSL

```bash
mkdir -p "$HOME/.agents/skills"
git clone https://github.com/lplplpl666/coordination-crystal-design.git \
  "$HOME/.agents/skills/coordination-crystal-design"
```

Windows PowerShell

```powershell
$codexSkillDir = Join-Path $HOME '.agents/skills'
New-Item -ItemType Directory -Force -Path $codexSkillDir | Out-Null
git clone https://github.com/lplplpl666/coordination-crystal-design.git (Join-Path $codexSkillDir 'coordination-crystal-design')
```

如果使用 GitHub 的 **Code → Download ZIP**，解压后把目录命名为 `coordination-crystal-design`。如果收到本地安装包，将其中的 `coordination-crystal-design` 文件夹解压到同一技能目录。首次安装后在 Codex 中确认可选到 `$coordination-crystal-design`。同名技能已有旧版时，选中这个版本所在的工作区，或按自己的技能管理方式更新旧版。 [Codex 技能目录说明](https://developers.openai.com/codex/skills/)

## 运行依赖

使用 Python 3.11 或更高版本。整理证据、排序和实验表只用标准库。完整候选 CIF 审计需要科学依赖。建议在独立 Python 环境中安装。

```bash
python -m pip install numpy ase pymatgen
```

按需安装 `pormake==0.2.3` 用于拓扑装配，`rdkit` 用于有机配体构象，或 `crystal-pore-blender` 用于数值孔道计算。可用 Mercury 或 VESTA 查看 CIF 的配位及周期堆积。 [工具和用法](references/toolchain.md) · [CIF 验收合同](references/cif-audit.md)

## 在 Codex 中使用

```text
$coordination-crystal-design
我给出可用的金属盐和配体。先核对最接近的公开实验，列出最可能的相和主要竞争相。
请给出可以审计的候选 CIF，并在六锅预算内给出能区分这些结构的实验表。
只在有合理堆积与客体模型时计算孔道。
```

v0.3.0 将成相证据和 CIF 可交付状态独立记录，并明确区分配位连接模型与有依据的堆积候选。评估预测命中、CIF 能力和运行时间时可使用同模型盲测口径。 [技能入口](SKILL.md) · [盲测说明](references/benchmark.md)
