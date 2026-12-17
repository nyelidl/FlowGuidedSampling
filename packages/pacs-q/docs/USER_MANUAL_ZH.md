# PaCS-Q 2.0.0 · 用户手册

[English](USER_MANUAL_EN.md) | [日本語](USER_MANUAL_JA.md) | [简体中文](USER_MANUAL_ZH.md) | [ภาษาไทย](USER_MANUAL_TH.md)

## 1. PaCS-Q 如何选择轨迹

每轮模拟从同一构象出发，生成多条短程 MD 轨迹。PaCS-Q 对各条轨迹中保存的帧打分，选出下一轮的起始构象。例如，研究配体进入口袋的过程时，可以选择配体与口袋中心距离最短的那一帧。

| 任务 | 命令 |
|---|---|
| 用 OpenMM 或 AMBER 运行经典 MD | `pacs_q_md` |
| 用 `sander` 或 `sander.MPI` 运行 AMBER QM/MM | `pacs_q` |
| 用 OpenMM 运行 FM-PaCS-MD | `pacs_q_fm` |
| 准备输入、查看进度或合并轨迹 | `pacs_q_tool` |

如果想在模拟过程中持续施加牵引力，请使用 [FM-SMD](../../fm-smd/README.md)。

## 2. 安装

[安装 FlowGuidedSampling](../../../docs/installation.md) 时会一并安装 PaCS-Q、FM-Guidance、FM-SMD 和 OpenMM。激活环境后，可直接从第 3 节开始。

单独安装 PaCS-Q 时，请在支持文件锁的 POSIX 系统中使用 Python 3.10 或更高版本。进入 `packages/pacs-q`，创建虚拟环境后，按模拟类型选择一种安装方式。使用 AMBER 或 MPI 时，请先将相应程序加入 `PATH`。运行 FM-PaCS-MD 需要 Python 3.11 或更高版本，以及 [FM-Guidance 所需的 PyTorch 和 PyG 扩展](../../fm-guidance/docs/installation.md)。

### 创建虚拟环境

```bash
python -m venv .venv
source .venv/bin/activate
```

### OpenMM

```bash
python -m pip install '.[openmm]'
pacs_q_md --version
```

### AMBER / QM/MM

```bash
python -m pip install .
pacs_q --version
```

### OpenMM + FM-Guidance

```bash
python -m pip install '../fm-guidance[train]' '.[fm]'
pacs_q_fm --version
```

## 3. 用距离引导完成第一次模拟

在 `packages/pacs-q` 目录下运行这个六原子 OpenMM 示例。模拟共两轮，每轮生成两条轨迹，选出两组原子之间距离最短的帧。

打开 `examples/results_distance/progress.dat`，可以看到初始距离和每轮选中构象的距离。合并后，在结果目录下同时加载 `analysis/merged_topology.pdb` 和 `analysis/merged.dcd` 即可查看轨迹。

```bash
pacs_q_tool check examples/distance.yaml
pacs_q_md --config examples/distance.yaml
pacs_q_tool status --run-dir examples/results_distance
pacs_q_tool merge --run-dir examples/results_distance
```

## 4. 用 YAML 配置自己的体系

用 `pacs_q_tool list` 查看可选方法，用 `info` 查看参数。用 `init` 生成模板后，先填好标有 `REQUIRED` 的项目，再用 `check` 检查配置。相对路径均以 YAML 文件所在目录为起点。

- 用 `engine.type` 指定 MD 引擎，用 `selection.type` 指定选择方法。同一层级的键名不能重复。
- `md_length_ps` 是**每条轨迹**的时长，`candidates` 是每轮的轨迹数。输出间隔应为积分步长的整数倍，且轨迹时长应能被存帧间隔整除。
- 原子组可用 MDAnalysis 选择表达式、以 `:`、`@` 或 `!` 开头的 AMBER 掩码，或从 0 开始的有序原子索引列表指定。
- 使用 `--config` 时，命令行参数可以覆盖 YAML 中的总轮数（`-cy`）、每轮轨迹数（`-cd`）、拓扑（`-p`）、起始坐标（`-c`）和输出目录（`-d`）。

下表中，`*` 表示必填，`null` 表示未指定。模板中已填写的值优先于表中的默认值。例如，FM 模板采用 NVT 系综，每条轨迹长 10 ps，每 0.2 ps 保存一帧，摩擦系数为 2 ps⁻¹。

```bash
pacs_q_tool list
pacs_q_tool info distance
pacs_q_tool init distance --engine openmm -o distance.yaml
```

填好 `distance.yaml` 中的必填项后，再检查配置。

```bash
pacs_q_tool check distance.yaml
```

### `system`

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `topology` | `str` | `*` | — | — |
| `coordinates` | `str` | `*` | — | — |

### `sampling`

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `cycles` | `int` | `100` | — | ≥ 1 |
| `candidates` | `int` | `5` | — | ≥ 1 |
| `md_length_ps` | `int / float` | `100.0` | ps | ≥ 1e-05 |
| `seed_protocol` | `str` | `"pacsq_v2"` | — | pacsq_v2, manuscript |
| `system_id` | `str` | `null` | — | — |
| `replica` | `int` | `null` | — | ≥ 1 |

### `output`

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `directory` | `str` | `"results"` | — | — |
| `trajectory_interval_ps` | `int / float` | `2.0` | ps | ≥ 1e-05 |
| `energy_interval_ps` | `int / float` | `null` | ps | ≥ 1e-05 |
| `checkpoint_interval_ps` | `int / float` | `null` | ps | ≥ 1e-05 |
| `strip_water` | `bool` | `false` | — | — |
| `strip_ions` | `bool` | `false` | — | — |
| `removable_ions` | `list` | `[]` | — | — |

## 5. 选择集体变量和筛选方式

每次模拟用一个集体变量（CV）选择构象。将 `objective` 设为 `minimize` 取最小值，设为 `maximize` 取最大值，或设为 `target` 选取最接近目标值 `target` 的帧。周期性变量可用 `period` 指定周期，单位与目标值相同。FM 始终选取投影最大的帧。

下面的示例中，`demo_inputs/` 下的文件已随软件附带。路径以 `inputs/` 开头的示例需要换成你自己的体系文件，并相应调整原子选择。

### 距离 · `distance`

计算 `group1` 和 `group2` 的中心距离，单位为 Å。用 `center1` 和 `center2` 分别选择质心或几何中心。研究结合过程可选取距离最小的帧，研究解离过程则可选取距离最大的帧。使用周期边界时，程序先还原完整分子，再计算最近镜像之间的距离。

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `group1` | `str / list` | `*` | — | — |
| `group2` | `str / list` | `*` | — | — |
| `center1` | `str` | `"mass"` | — | mass, geometry |
| `center2` | `str` | `"mass"` | — | mass, geometry |
| `periodic` | `bool` | `true` | — | — |

[`examples/distance.yaml`](../examples/distance.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NVT
    nonbonded_method: CutoffPeriodic
  platform:
    name: Reference
selection:
  type: distance
  group1:
  - 3
  - 4
  - 5
  group2:
  - 0
  - 1
  - 2
output:
  directory: results_distance
  trajectory_interval_ps: 0.002
  strip_water: false
```

### RMSD · `rmsd`

计算 `group` 相对于 `reference` 的 RMSD，单位为 Å。默认用同一组原子进行结构对齐和 RMSD 计算。若想在蛋白质对齐后计算配体 RMSD，用 `group` 选择配体，用 `alignment` 和 `reference_alignment` 分别选择两个结构中用于对齐的蛋白质原子。参考结构中的配体选择表达式不同时，另设 `reference_group`。

请核对两组原子的名称和顺序，包括对称等价的原子。只有坐标已经对齐时才使用 `fit: false`。

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `group` | `str / list` | `*` | — | — |
| `reference` | `str` | `*` | — | — |
| `reference_group` | `str / list` | `null` | — | — |
| `alignment` | `str / list` | `null` | — | — |
| `reference_alignment` | `str / list` | `null` | — | — |
| `periodic` | `bool` | `true` | — | — |
| `fit` | `bool` | `true` | — | — |

[`examples/rmsd.yaml`](../examples/rmsd.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NVT
    nonbonded_method: CutoffPeriodic
  platform:
    name: Reference
selection:
  type: rmsd
  group:
  - 0
  - 1
  - 2
  reference: demo_inputs/ref.pdb
output:
  directory: results_rmsd
  trajectory_interval_ps: 0.002
  strip_water: false
```

```bash
pacs_q_tool check examples/rmsd.yaml
pacs_q_md --config examples/rmsd.yaml
```

### 接触数 · `contact`

统计两组之间距离在 `cutoff_A` 以内的原子对或残基对。`pairs: atom` 按原子对计数。`pairs: residue` 按残基对计数，两个残基之间只要有一对原子满足距离条件，就记为一次接触。同一对只计一次，原子或残基与自身的接触不计入。

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `group1` | `str / list` | `*` | — | — |
| `group2` | `str / list` | `*` | — | — |
| `cutoff_A` | `int / float` | `4.5` | A | ≥ 0.001 |
| `pairs` | `str` | `"atom"` | — | atom, residue |
| `periodic` | `bool` | `true` | — | — |

[`examples/contact.yaml`](../examples/contact.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NVT
    nonbonded_method: CutoffPeriodic
  platform:
    name: Reference
selection:
  type: contact
  group1:
  - 0
  - 1
  - 2
  group2:
  - 3
  - 4
  - 5
  objective: maximize
output:
  directory: results_contact
  trajectory_interval_ps: 0.002
  strip_water: false
```

```bash
pacs_q_tool check examples/contact.yaml
pacs_q_md --config examples/contact.yaml
```

### 回转半径 · `rg`

用回转半径（Å）跟踪 `group` 的收缩或扩张。`center: mass` 按原子质量加权，`center: geometry` 对所有原子赋予相同权重。使用周期边界时，请选择能明确归入同一周期镜像的原子组。

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `group` | `str / list` | `*` | — | — |
| `center` | `str` | `"mass"` | — | mass, geometry |
| `periodic` | `bool` | `true` | — | — |

[`examples/rg.yaml`](../examples/rg.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NVT
    nonbonded_method: CutoffPeriodic
  platform:
    name: Reference
selection:
  type: rg
  group:
  - 0
  - 1
  - 2
output:
  directory: results_rg
  trajectory_interval_ps: 0.002
  strip_water: false
```

```bash
pacs_q_tool check examples/rg.yaml
pacs_q_md --config examples/rg.yaml
```

### 溶剂可及表面积 · `sasa`

用 Shrake–Rupley 法计算溶剂可及表面积（Å²）。默认探针半径为 1.4 Å，每个原子球面取 240 个点。计算遮挡时默认考虑所有非水原子和全部目标原子。将 `occluders` 设为 `all` 可把水分子也计算在内。表面积在去除轨迹中的溶剂之前计算。

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `group` | `str / list` | `*` | — | — |
| `occluders` | `str / list` | `null` | — | — |
| `probe_radius_A` | `int / float` | `1.4` | A | ≥ 0.001 |
| `sphere_points` | `int` | `240` | — | ≥ 12 |
| `periodic` | `bool` | `true` | — | — |

[`examples/sasa.yaml`](../examples/sasa.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NVT
    nonbonded_method: CutoffPeriodic
  platform:
    name: Reference
selection:
  type: sasa
  group:
  - 0
  - 1
  - 2
output:
  directory: results_sasa
  trajectory_interval_ps: 0.002
  strip_water: false
```

```bash
pacs_q_tool check examples/sasa.yaml
pacs_q_md --config examples/sasa.yaml
```

**原子半径（Å）** · H 1.20, C 1.70, N 1.55, O 1.52, F 1.47, Na 2.27, Mg 1.73, P 1.80, S 1.80, Cl 1.75, K 2.75, Ca 2.31, Mn 1.97, Fe 1.94, Co 1.92, Ni 1.63, Cu 1.40, Zn 1.39, Se 1.90, Br 1.85, I 1.98

### 有符号距离 · `signed_distance`

用 `reference` 指定参考原子组，或用 `reference_point_A` 指定固定参考点。从参考位置指向 `group` 中心的位移在单位化的 `axis` 上的投影就是有符号距离，单位为 Å。目标穿过参考平面时，距离的正负号会改变。

研究跨膜运动时，选择垂直于膜平面的轴，优先使用倒易晶格矢量的方向。该轴不会随膜的倾斜而转动。跨轮次或续跑时，程序分别跟踪目标和参考组的周期镜像。

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `group` | `str / list` | `*` | — | — |
| `reference` | `str / list` | `null` | — | — |
| `reference_point_A` | `list` | `null` | A | — |
| `axis` | `list` | `[0.0, 0.0, 1.0]` | — | — |
| `center` | `str` | `"mass"` | — | mass, geometry |
| `periodic` | `bool` | `true` | — | — |

[`examples/signed_distance.yaml`](../examples/signed_distance.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NVT
    nonbonded_method: CutoffPeriodic
  platform:
    name: Reference
selection:
  type: signed_distance
  group:
  - 3
  - 4
  - 5
  reference:
  - 0
  - 1
  - 2
  axis:
  - 0
  - 0
  - 1
output:
  directory: results_signed_distance
  trajectory_interval_ps: 0.002
  strip_water: false
```

```bash
pacs_q_tool check examples/signed_distance.yaml
pacs_q_md --config examples/signed_distance.yaml
```

研究跨膜运动时，在 `examples/membrane.yaml` 中指定已溶剂化的膜体系。用沿膜法向高度相近的原子定义参考平面，并缩短存帧间隔，以便观察穿越过程。

[`examples/membrane.yaml`](../examples/membrane.yaml)

```yaml
system: {topology: inputs/membrane.prmtop, coordinates: inputs/membrane.rst7}
sampling: {cycles: 20, candidates: 5, md_length_ps: 10.0}
engine:
  type: openmm
  simulation: {ensemble: NVT, timestep_fs: 2.0, temperature_K: 300.0, friction_ps_inverse: 2.0}
  platform: {name: CUDA, precision: mixed}
selection:
  type: signed_distance
  objective: minimize
  group: ":LIG"
  reference: ":POPC@P"
  axis: [0.0, 0.0, 1.0]
  periodic: true
output: {directory: results_membrane, trajectory_interval_ps: 0.2}
```

```bash
pacs_q_tool check examples/membrane.yaml
pacs_q_md --config examples/membrane.yaml
```

### FM 投影 · `fm`

设配体有 `N` 个重原子，预测向量场为 `V`，蛋白质与本轮起始结构对齐后配体重原子的位移为 `D`。配体不单独拟合。得分为 `S = dot(V, D) / (sqrt(N) * norm(V))`，单位为 Å。即使所有得分都为负，也选择得分最高的帧。每轮的预测方向都可能变化，跨轮次比较构象时可另行记录距离或 RMSD。

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `checkpoint` | `str` | `*` | — | — |
| `ligand` | `str` | `*` | — | — |
| `protein_selection` | `str / list` | `"protein"` | — | — |
| `ligand_selection` | `str / list` | `"resname LIG"` | — | — |
| `mapping` | `str` | `null` | — | — |
| `protein` | `str` | `null` | — | — |
| `embeddings` | `str` | `null` | — | — |
| `esm_weights` | `str` | `null` | — | — |
| `esm_cache` | `str` | `null` | — | — |
| `graph` | `str` | `null` | — | — |
| `graph_ligand` | `str` | `null` | — | — |
| `device` | `str` | `"cpu"` | — | — |
| `weights` | `str` | `null` | — | ema, raw |

预训练和微调模型的配置示例见第 7 节。

## 6. 设置 MD 引擎

**OpenMM** 在 NVE 系综下使用 Verlet 积分器，在 NVT 或 NPT 系综下使用 Langevin 或 LangevinMiddle。NPT 需要周期性非键相互作用，蒙特卡洛压强耦合器默认设为 1 bar，每 25 步尝试改变一次体积。使用 PME 时，请检查晶胞尺寸和截断距离。

在 GPU 上运行可选择 `CUDA` 或 `OpenCL`，在 CPU 上可选择 `CPU` 或 `Reference`。设备编号用引号括起，例如 `device_index: "0"`。初始构象和各条候选轨迹可以分别选择沿用已有速度，或按设定温度重新分配速度。能量日志和临时检查点可分别设置保存间隔。

**AMBER 和 QM/MM** 使用 `md_input` 指定 AMBER 输入文件。将 `md_length_ps` 设为 `nstlim × dt`，将 `trajectory_interval_ps` 设为 `ntwx × dt`。下方的经典 MD 和 QM/MM 示例分别使用 `pmemd.cuda` 和 `sander`。

### `engine.type: openmm`

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `random_seed` | `int` | `20261201` | — | ≥ 1 |

#### `engine.simulation`

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `ensemble` | `str` | `"NPT"` | — | NVE, NVT, NPT |
| `timestep_fs` | `int / float` | `2.0` | fs | ≥ 0.001 |
| `temperature_K` | `int / float` | `300.0` | K | ≥ 0.01 |
| `friction_ps_inverse` | `int / float` | `1.0` | ps^-1 | ≥ 1e-05 |
| `integrator` | `str` | `"langevin_middle"` | — | langevin_middle, langevin, verlet |
| `constraints` | `str` | `"HBonds"` | — | none, HBonds, AllBonds, HAngles |
| `context_box` | `str` | `"topology"` | — | topology, state |
| `rigid_water` | `bool` | `true` | — | — |
| `constraint_tolerance` | `int / float` | `1e-05` | — | ≥ 1e-10 |
| `nonbonded_method` | `str` | `"PME"` | — | PME, Ewald, LJPME, CutoffPeriodic, CutoffNonPeriodic, NoCutoff |
| `nonbonded_cutoff_nm` | `int / float` | `1.0` | nm | ≥ 0.001 |
| `ewald_error_tolerance` | `int / float` | `0.0005` | — | ≥ 1e-10 |
| `pressure_bar` | `int / float` | `null` | bar | ≥ 0.01 |
| `barostat_interval_steps` | `int` | `null` | steps | ≥ 1 |
| `hydrogen_mass_amu` | `int / float` | `null` | amu | ≥ 1.0 |
| `initial_velocities` | `str` | `"input"` | — | input, thermal |
| `candidate_velocities` | `str` | `"thermal"` | — | input, thermal |
| `minimize_first_cycle` | `bool` | `false` | — | — |

#### `engine.platform`

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `name` | `str` | `"auto"` | — | — |
| `device_index` | `str` | `null` | — | — |
| `precision` | `str` | `null` | — | single, mixed, double |
| `deterministic_forces` | `bool` | `null` | — | — |
| `cpu_threads` | `int` | `null` | — | ≥ 1 |

[`examples/nve.yaml`](../examples/nve.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NVE
    nonbonded_method: CutoffPeriodic
    integrator: verlet
  platform:
    name: Reference
selection:
  type: distance
  group1:
  - 3
  - 4
  - 5
  group2:
  - 0
  - 1
  - 2
output:
  directory: results_nve
  trajectory_interval_ps: 0.002
  strip_water: false
```

```bash
pacs_q_tool check examples/nve.yaml
pacs_q_md --config examples/nve.yaml
```

[`examples/npt.yaml`](../examples/npt.yaml)

```yaml
system:
  topology: demo_inputs/system.prmtop
  coordinates: demo_inputs/init.npz
sampling:
  cycles: 2
  candidates: 2
  md_length_ps: 0.008
engine:
  type: openmm
  simulation:
    ensemble: NPT
    nonbonded_method: CutoffPeriodic
    integrator: langevin_middle
  platform:
    name: Reference
selection:
  type: distance
  group1:
  - 3
  - 4
  - 5
  group2:
  - 0
  - 1
  - 2
output:
  directory: results_npt
  trajectory_interval_ps: 0.002
  strip_water: false
```

```bash
pacs_q_tool check examples/npt.yaml
pacs_q_md --config examples/npt.yaml
```

### `engine.type: amber`

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `executable` | `str` | `"pmemd.cuda"` | — | — |
| `md_input` | `str` | `*` | — | — |
| `launcher` | `list` | `[]` | — | — |
| `options` | `list` | `[]` | — | — |
| `random_seed` | `int` | `20261201` | — | ≥ 1 |
| `auxiliary_inputs` | `list` | `[]` | — | — |

[`examples/amber.yaml`](../examples/amber.yaml)

```yaml
system: {topology: demo_inputs/system.prmtop, coordinates: demo_inputs/init.npz}
sampling: {cycles: 2, candidates: 1, md_length_ps: 0.004}
engine: {type: amber, executable: pmemd.cuda, md_input: tutorial_mm.in}
selection: {type: distance, group1: [0], group2: [3]}
output: {directory: results_amber, trajectory_interval_ps: 0.002}
```

```bash
pacs_q_tool check examples/amber.yaml
pacs_q_md --config examples/amber.yaml
```

### `engine.type: qmmm`

| 键 | 类型 | 默认值 | 单位 | 范围或选项 |
|---|---|---|---|---|
| `executable` | `str` | `"sander.MPI"` | — | — |
| `md_input` | `str` | `*` | — | — |
| `launcher` | `list` | `["mpirun", "-np", "24"]` | — | — |
| `options` | `list` | `[]` | — | — |
| `random_seed` | `int` | `20261201` | — | ≥ 1 |
| `auxiliary_inputs` | `list` | `[]` | — | — |
| `orca_template` | `str` | `null` | — | — |

[`examples/qmmm.yaml`](../examples/qmmm.yaml)

```yaml
system: {topology: demo_inputs/system.prmtop, coordinates: demo_inputs/init_nonperiodic.npz}
sampling: {cycles: 2, candidates: 1, md_length_ps: 0.004}
engine: {type: qmmm, executable: sander, launcher: [], md_input: tutorial_qmmm.in}
selection: {type: rmsd, group: [0, 1, 2], reference: demo_inputs/ref.pdb}
output: {directory: results_qmmm, trajectory_interval_ps: 0.002}
```

```bash
pacs_q_tool check examples/qmmm.yaml
pacs_q --config examples/qmmm.yaml
```

## 7. 用 PaCS-Q 运行 FM-PaCS-MD

FM-PaCS-MD 用流匹配（FM）预测的运动方向选择下一轮的起始构象。

每轮开始时，FM-Guidance 根据当前复合物构象，在流时间 `t = 0` 预测每个配体重原子的运动方向。随后，OpenMM 生成多条不施加 FM 偏置的短轨迹。PaCS-Q 将每一帧的蛋白质与本轮起始结构对齐，计算配体位移在预测方向上的投影，选取投影最大的帧。打分时无需指定口袋中心或配体的参考姿势。

[5TI7 示例](../../../docs/5ti7.md)提供了预训练模型和配套输入，可以直接运行。

### 创建 FM 配置

```bash
pacs_q_tool init fm --engine openmm -o fm.yaml
```

**ESM-2 嵌入**可在预训练和微调模型间复用。

- 用 `PACSQ_ESM_CACHE` 指定序列缓存目录。默认位置是 `$XDG_CACHE_HOME/pacsq/esm2_t33_650M_UR50D`。未设置 `XDG_CACHE_HOME` 时，使用 `~/.cache/pacsq/esm2_t33_650M_UR50D`。每条链的缓存文件以氨基酸序列的 SHA-256 值命名，扩展名为 `.pt`。
- 对尚无缓存的序列，用 `PACSQ_ESM_WEIGHTS` 指定本地 ESM-2 650M 权重文件。YAML 中的 `esm_cache` 和 `esm_weights` 优先于环境变量。
- 如需直接读取已计算的嵌入，用 `embeddings` 指定文件。按受体链的顺序排列张量，每条链的维度为残基数 × 1,280。

### 使用预训练模型

1. 准备 AMBER 拓扑、与之匹配的起始状态、含一个配体的 SDF 和预训练权重文件。核对 SDF 中的成键关系和立体化学。模型使用当前 MD 坐标，因此 SDF 中的配体构象无需与起始姿势一致。
2. 用 `protein_selection` 选择完整的蛋白质链，用 `ligand_selection` 选择一个通过非共价作用结合的完整配体残基。检查每个蛋白质残基的主链原子 N、CA、C 是否齐全且各有一个。
3. 准备完毕后，在 `fm_cache/…/atom_map.json` 中核对 SDF 与拓扑文件的原子对应关系。若根据成键关系和立体化学仍无法区分化学环境不同的原子，请用 `mapping` 指定映射。

使用已生成的分子图时，请同时提供配套的 `graph`、`graph_ligand` 和 `mapping` 文件。模型和分子图文件请从可信来源获取。

在 `fm.yaml` 中填写输入路径、原子选择和计算设备。下方给出了配置示例和运行命令。

[`examples/fm.yaml`](../examples/fm.yaml)

```yaml
system:
  topology: inputs/system.prmtop
  coordinates: inputs/system.rst7
sampling: {cycles: 100, candidates: 5, md_length_ps: 10.0}
engine:
  type: openmm
  simulation: {ensemble: NVT, timestep_fs: 2.0, temperature_K: 300.0, friction_ps_inverse: 2.0}
  platform: {name: CUDA, device_index: "0", precision: mixed, deterministic_forces: true}
selection:
  type: fm
  checkpoint: inputs/pretrained.pt
  protein_selection: protein
  ligand_selection: resname LIG
  ligand: inputs/ligand.sdf
  weights: ema
  device: cuda
output: {directory: results_fm, trajectory_interval_ps: 0.2, strip_water: true, strip_ions: false}
```

```bash
pacs_q_tool prepare fm --config fm.yaml
pacs_q_fm --config fm.yaml
```

### 使用微调模型

用 [FM-Guidance 微调模型](../../fm-guidance/docs/finetuning.md)后，将 `checkpoint` 指向微调后的权重文件，并更换 `output.directory`。TA-M2 使用 `weights: raw`，预训练的 epoch-400 模型使用 `weights: ema`。

[`examples/fm_finetuned.yaml`](../examples/fm_finetuned.yaml)

```yaml
system:
  topology: inputs/system.prmtop
  coordinates: inputs/system.rst7
sampling: {cycles: 100, candidates: 5, md_length_ps: 10.0}
engine:
  type: openmm
  simulation: {ensemble: NVT, timestep_fs: 2.0, temperature_K: 300.0, friction_ps_inverse: 2.0}
  platform: {name: CUDA, device_index: "0", precision: mixed, deterministic_forces: true}
selection:
  type: fm
  checkpoint: inputs/finetuned.pt
  protein_selection: protein
  ligand_selection: resname LIG
  ligand: inputs/ligand.sdf
  weights: raw
  device: cuda
output: {directory: results_ft, trajectory_interval_ps: 0.2, strip_water: true, strip_ions: false}
```

```bash
pacs_q_tool check examples/fm_finetuned.yaml
pacs_q_fm --config examples/fm_finetuned.yaml
```

### 同时记录距离和 RMSD

在 YAML 中加入 `observables`，可以将其他测量值写入 `progress.dat`，同时保持原有的选帧规则。下例记录口袋距离和配体 RMSD。请按实际体系调整残基编号、原子名称和参考结构的原子顺序。

```yaml
observables:
  pocket_distance:
    type: distance
    group1: "resname LIG"
    group2: "resid 25 26"
  reference_rmsd:
    type: rmsd
    group: "resname LIG and not name H*"
    reference: reference.pdb
    alignment: "protein and name CA"
    reference_alignment: "protein and name CA"
```

## 8. 查看结果和续跑

`progress.dat` 记录每轮选中构象的得分。第 0 轮是起始构象，此时还没有可用于计算位移的前一帧，因此 FM 得分为 `nan`。如需比较不同轮次的构象，可在 `observables` 中记录距离或 RMSD。

`Aggregate_MD_ps` 统计所有候选轨迹的累计时长。例如，每轮生成 5 条 10 ps 的轨迹，累计时长就增加 50 ps。要查看选中路径的实际时长，请在合并轨迹后读取 `analysis/frame_metadata.csv` 中的 `selected_path_ps`。

续跑时沿用原输入和配置。PaCS-Q 从上一轮保存的 `selected_restart.npz` 恢复状态，重新计算中断的那一轮。要延长模拟，将 `sampling.cycles` 增大到期望的**总轮数**即可。

```text
results/
  initial/state.npz
  initial/stored.pdb
  resolved_config.yaml
  run_metadata.json
  progress.dat
  cycles/000001/candidate_scores.csv
  cycles/000001/cycle.json
  cycles/000001/selected_segment.npz
  cycles/000001/selected_restart.npz
  fm_cache/
  analysis/
```

**距离引导示例**

```bash
pacs_q_md --config examples/distance.yaml --resume
```

**FM 引导示例**

```bash
pacs_q_fm --config fm.yaml --resume
```

## 9. 合并并查看选中路径

在结果目录中运行下列命令，或用 `--run-dir` 指定结果目录。合并后的轨迹从初始构象开始，每轮只保留选中轨迹从起点到选中帧的片段。合并时程序会将跨越周期边界的分子拼回完整形态。建议缩短存帧间隔，以便跟踪跨越边界的运动。

查看轨迹时，先加载拓扑文件 `analysis/merged_topology.pdb`，再读入 `analysis/merged.dcd`。要查看某一帧来自哪一轮、哪条候选轨迹，请查阅 `analysis/frame_metadata.csv`。

```bash
pacs_q_tool status
pacs_q_tool merge
pacs_q_tool vmd
```

在结果目录中打开 VMD，在 Tk Console 中加载生成的脚本。

```tcl
source v.vmd
```

如需释放磁盘空间，先用下面的命令查看临时文件列表。确认后可用 `pacs_q_tool clean` 删除列出的文件。

```bash
pacs_q_tool clean --dry-run
```

## 10. 从轨迹中去除水或离子

如果后续分析还需要完整轨迹，保留 `strip_water` 和 `strip_ions` 的默认值 `false`，在合并时再去除溶剂。如果希望节省磁盘空间，可以在 `output` 中提前开启这两项设置。保存时省略的原子无法从轨迹中恢复。

`strip_water` 会去除程序识别出的水残基。要去除离子，在 `removable_ions` 中列出相应的残基名，或在合并时使用 `--removable-ion`。只列出要移除的体相离子，以免误删结构金属。构象打分和续跑始终使用完整体系。

```bash
pacs_q_md --config examples/stripped.yaml
pacs_q_tool merge --run-dir examples/results_stripped --strip-water --strip-ions --removable-ion 'Na+'
pacs_q_tool vmd --run-dir examples/results_stripped
```

## 11. 常见问题

| 问题 | 处理方法 |
|---|---|
| 提示 `Required optional dependency not installed` | 先确认已激活安装时的环境，再按第 2 节补装相应依赖。 |
| 无法识别 YAML 键名或引擎 | 用 `pacs_q_tool init` 生成新模板，对照检查配置。 |
| CUDA 初始化失败或显存不足 | 检查驱动、设备编号和可用显存。如需改用 CPU，将 `engine.platform.name` 设为 `CPU`，使用 FM 时再将 `selection.device` 设为 `cpu`。 |
| 缺少 ESM 嵌入 | 检查序列缓存，或用 `PACSQ_ESM_WEIGHTS` 指定本地 ESM-2 权重文件。 |
| 无法识别模型权重 | 按模型设置 `weights: ema` 或 `weights: raw`。 |
| 原子映射失败 | 核对 SDF，确保选中了一个完整的配体残基，且蛋白质各残基均有 N、CA 和 C 原子。若仍有多种匹配方式，请指定原子映射。 |
| 无法确定周期边界下的组中心 | 检查晶胞向量，改用空间上紧凑的原子组或单一参考平面。 |
| DCD 原子数不符 | 加载与 DCD 同一次合并生成的 PDB。 |
| 续跑时输入或版本不匹配 | 恢复原始文件和软件版本。若已更改输入，请换用新的输出目录。 |

## 12. 沿用 1.x 的输入文件

已有的 1.x 任务请用原版本续跑。合并旧轨迹时，保留完整的 `sum-all.sh` 记录，并用 `--initial` 指定起始重启文件。

用旧参数启动新模拟时，`-md` 指定 AMBER 输入，`-qm` 指定 QM/MM 输入，`-r` 指定 RMSD 参考结构。按距离选择时，`-m b` 用于结合，`-m u` 用于解离。OpenMM 的 `-cf` 文件支持 `temperature`、`pressure`、`timestep`、`friction`、`steps` 和 `traj_interval`。

在 2.0 中，`--resume -cy 150` 表示续跑至总计 150 轮，`--rerun -cy 50` 表示在兼容的运行记录上再增加 50 轮。

**1.x**

```bash
pacs_q_tool merge --run-dir old/MDrun --initial old/start.rst7
```

**OpenMM**

```bash
pacs_q_md -cy 100 -cd 5 -e OpenMM -cf legacy.json -p system.prmtop -c system.rst7 -s 'resname LIG' -s2 'resid 25' -m b
```

**YAML**

```bash
pacs_q_md --config distance.yaml --resume -cy 150
```

## 13. 如何引用软件

软件请引用 [FlowGuidedSampling](../../../CITATION.cff)，PaCS-Q 的方法和工具包请引用下方两篇论文。使用 FM-PaCS-MD 时，请同时引用[介绍该方法的论文](../../../README.md#citation)。

- [PaCS-Q · J. Chem. Theory Comput.](https://doi.org/10.1021/acs.jctc.5c00169)
- [PaCS-Q · J. Chem. Inf. Model.](https://doi.org/10.1021/acs.jcim.5c00936)

[PaCS-Q 参考文献](../CITATION.cff) · [第三方软件许可](../THIRD_PARTY_NOTICES.md)
