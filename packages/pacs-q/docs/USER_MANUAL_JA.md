# PaCS-Q 2.0.0 · ユーザーマニュアル

[English](USER_MANUAL_EN.md) | [日本語](USER_MANUAL_JA.md) | [简体中文](USER_MANUAL_ZH.md) | [ภาษาไทย](USER_MANUAL_TH.md)

## 1. PaCS-Q のしくみ

PaCS-Q は同じ構造から短い分子動力学（MD）シミュレーションを複数実行します。保存した全フレームを集団変数（CV）の値で順位付けし、選んだ 1 フレームを次のサイクルの出発点にします。

- `pacs_q_md` で OpenMM または AMBER の古典 MD を実行します。
- `pacs_q` で AMBER の `sander` または `sander.MPI` を使って QM/MM MD を実行します。
- `pacs_q_fm` で OpenMM を使って FM-PaCS-MD を実行します。
- `pacs_q_tool` で設定の作成と確認、進捗の確認、軌道の結合を行います。

MD 中に力を加えてリガンドを誘導するには [FM-SMD](../../fm-smd/README.md) を使います。

## 2. インストール

[FlowGuidedSampling のインストーラー](../../../docs/installation.md)で PaCS-Q、FM-Guidance、FM-SMD と OpenMM をまとめてインストールできます。仮想環境を有効にしたら、第 3 章に進んでください。

PaCS-Q を個別にインストールする場合は、ファイルロックに対応した POSIX 環境と Python 3.10 以降を用意し、`packages/pacs-q` に移動します。

- AMBER を使う場合は、使用する AMBER または AmberTools の実行ファイルを `PATH` に追加します。MPI で実行する場合はランチャーも用意します。
- OpenMM で古典 MD を実行する場合は `.[openmm]` を選びます。
- FM-PaCS-MD を実行する場合は Python 3.11 以降と `.[fm]` が必要です。PyTorch のバージョンに合う `torch-cluster` と `torch-scatter` を使います。

### 仮想環境の作成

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

## 3. 距離を使ってフレームを選ぶ

仮想環境を有効にし、`packages/pacs-q` で次のコマンドを実行します。`examples/distance.yaml` には 6 原子の系が設定されています。OpenMM で各サイクルに 2 本ずつ、計 2 サイクルの MD を行い、2 つの原子群の中心間距離が最も短いフレームを選びます。

各サイクルの距離は `examples/results_distance/progress.dat` で確認できます。`merge` の後、同じ結果ディレクトリの `analysis/merged_topology.pdb` と `analysis/merged.dcd` を一緒に開くと、選択した経路をたどれます。

```bash
pacs_q_tool check examples/distance.yaml
pacs_q_md --config examples/distance.yaml
pacs_q_tool status --run-dir examples/results_distance
pacs_q_tool merge --run-dir examples/results_distance
```

## 4. YAML 設定ファイルの作成

`pacs_q_tool list` で選択方法を調べ、`info` で各パラメーターを確認します。`init` でひな形を作成したら、`REQUIRED` を入力ファイルや原子の選択式に置き換え、`check` で確認します。相対パスの基準は YAML ファイルのあるディレクトリです。

- **入力項目**　表の `*` は必須項目です。`null` の扱いは項目によって異なり、自動設定または機能の無効化を表します。定義のないキーや重複したキーは使えません。
- **計算条件**　`engine.type` で MD エンジン、`selection.type` で選択方法を指定します。`md_length_ps` は候補軌道 1 本の長さです。出力間隔は積分時間刻みの整数倍とし、軌道の保存間隔で候補軌道の長さを割り切れるようにします。
- **原子の指定**　MDAnalysis の選択式、`:`、`@`、`!` で始まる AMBER マスク、または 0 から始まる原子番号のリストを使います。リストには使用する順に番号を並べます。
- **コマンドラインでの変更**　`--config` と併用すると、`-cy`、`-cd`、`-p`、`-c`、`-d` の指定が YAML に優先します。`-cf` などの旧形式のオプションは第 12 章を参照してください。

FM のひな形では候補軌道を 10 ps、保存間隔を 0.2 ps とし、NVT で摩擦係数を 2 ps⁻¹ に設定しています。

```bash
pacs_q_tool list
pacs_q_tool info distance
pacs_q_tool init distance --engine openmm -o distance.yaml
```

`distance.yaml` の必須項目を入力してから、設定を確認します。

```bash
pacs_q_tool check distance.yaml
```

### `system`

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
|---|---|---|---|---|
| `topology` | `str` | `*` | — | — |
| `coordinates` | `str` | `*` | — | — |

### `sampling`

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
|---|---|---|---|---|
| `cycles` | `int` | `100` | — | ≥ 1 |
| `candidates` | `int` | `5` | — | ≥ 1 |
| `md_length_ps` | `int / float` | `100.0` | ps | ≥ 1e-05 |
| `seed_protocol` | `str` | `"pacsq_v2"` | — | pacsq_v2, manuscript |
| `system_id` | `str` | `null` | — | — |
| `replica` | `int` | `null` | — | ≥ 1 |

### `output`

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
|---|---|---|---|---|
| `directory` | `str` | `"results"` | — | — |
| `trajectory_interval_ps` | `int / float` | `2.0` | ps | ≥ 1e-05 |
| `energy_interval_ps` | `int / float` | `null` | ps | ≥ 1e-05 |
| `checkpoint_interval_ps` | `int / float` | `null` | ps | ≥ 1e-05 |
| `strip_water` | `bool` | `false` | — | — |
| `strip_ions` | `bool` | `false` | — | — |
| `removable_ions` | `list` | `[]` | — | — |

## 5. フレームの選択方法

1 回の実行につき、フレームの選択に使う CV を 1 つ指定します。`selection.objective` で選択の基準を決めます。

- `minimize` は CV が最小のフレームを選びます。
- `maximize` は CV が最大のフレームを選びます。FM ではこの設定を使います。
- `target` は指定した `target` に最も近いフレームを選びます。周期的な CV には、CV と同じ単位で周期 `period` を指定できます。

ほかの CV も同時に記録するには、第 7 章の `observables` を使います。

### 距離 · `distance`

`group1` と `group2` の中心間距離（Å）を測ります。`center1` と `center2` にはそれぞれ重心（`mass`）または幾何中心（`geometry`）を指定します。2 群を近づけるには `minimize`、引き離すには `maximize` を選びます。周期境界下では分断された分子をつなぎ直してから、最も近い周期像との距離を求めます。

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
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

`group` と参照構造 `reference` のずれを RMSD（Å）で測ります。既定では `group` 自体を等しい重みで剛体フィットします。

タンパク質を重ねた後にリガンドの RMSD を求めるには、`group` にリガンド、`alignment` と `reference_alignment` に対応するタンパク質原子を指定します。参照側でリガンドの選択式が異なる場合は `reference_group` を使います。対称な原子も含め、対応する原子名と順序をそろえてください。`fit: false` はすでに座標系がそろっている場合に使います。

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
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

2 群の間で距離が `cutoff_A` 以内のペアを数えます。`pairs: atom` では原子対、`pairs: residue` では残基対を数えます。残基間に複数の原子対が接触していても、その残基対は 1 回だけ数えます。同じ原子同士や同じ残基同士の組は除外します。周期境界下では最小イメージ規約を使います。

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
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

### 回転半径 · `rg`

`group` の各原子が中心からどれだけ広がっているかを回転半径（Å）で表します。値が小さいほど構造はコンパクトです。`center: mass` では質量で重み付けし、`center: geometry` では全原子を等しく扱います。周期境界下で複数の分子を選ぶ場合は、同じ周期像にまとめられる近接した分子を指定します。

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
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

### 溶媒接触表面積 · `sasa`

Shrake–Rupley 法で `group` の溶媒接触表面積（SASA、Å²）を求めます。既定のプローブ半径は 1.4 Å で、各原子の球面にフィボナッチ格子で 240 点を配置します。

既定では、対象原子と水以外のすべての原子を使って表面の露出を判定します。溶媒の水も含める場合は `occluders: all` を指定します。SASA は軌道から水やイオンを除く前に計算します。

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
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

### 符号付き距離 · `signed_distance`

基準点から `group` の中心に向かうベクトルを、単位長さに正規化した `axis` に射影します（Å）。基準には原子群 `reference` の中心か、固定点 `reference_point_A` のどちらか一方を指定します。基準点を通り軸に垂直な面を横切ると、距離の符号が変わります。

周期境界下では対象と基準の位置を別々に追跡し、再開時にも引き継ぎます。膜を扱う場合は、膜法線に沿った周期セルの逆格子軸を選びます。`axis` は固定されているため、膜が傾いても向きは変わりません。

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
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

膜透過を調べるには、`examples/membrane.yaml` に溶媒和した膜系のファイルを指定します。膜法線方向の位置がそろった原子群を参照面に選び、膜の通過を追える間隔でフレームを保存します。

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

### FM ベクトル場への射影 · `fm`

予測ベクトル場を `V`、リガンド重原子の変位を `D`、重原子数を `N` とすると、射影スコア（Å）は `S = dot(V,D)/(sqrt(N)*norm(V))` です。タンパク質の主鎖を重ねた座標系で変位を計算し、リガンドだけの重ね合わせは行いません。

`objective: maximize` を使います。すべてのスコアが 0 以下でも最大のフレームを選びます。

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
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

事前学習済みモデルと微調整済みモデルの設定例は第 7 章にあります。

## 6. MD エンジンの設定

**OpenMM**　`engine.simulation` でアンサンブルと積分法を指定します。NVE には `verlet`、NVT と NPT には `langevin` または `langevin_middle` を使います。NPT では非結合相互作用に周期境界条件が必要です。既定の圧力は 1 bar で、25 ステップごとにモンテカルロ法で体積の変更を試みます。PME を使う場合は、周期セルの大きさに合わせてカットオフを設定します。

- `engine.platform.name` は GPU なら `CUDA` または `OpenCL`、CPU なら `CPU` または `Reference` を選びます。GPU 番号は `device_index: "0"` のように文字列で指定します。
- `initial_velocities` は初期構造の速度、`candidate_velocities` は各候補軌道の開始時の速度を決めます。`input` で元の速度を使い、`thermal` で設定温度に応じて速度を生成します。`random_seed` は速度の生成、積分器、圧力制御に使われます。

**AMBER と QM/MM**　`executable` で実行プログラム、`md_input` で AMBER 入力ファイルを指定します。`md_length_ps` は `nstlim × dt`、`trajectory_interval_ps` は `ntwx × dt` に合わせます。QM/MM の例では `sander` を使います。

### `engine.type: openmm`

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
|---|---|---|---|---|
| `random_seed` | `int` | `20261201` | — | ≥ 1 |

#### `engine.simulation`

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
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

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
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

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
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

| キー | 型 | 既定値 | 単位 | 範囲または選択肢 |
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

## 7. PaCS-Q で FM-PaCS-MD を実行する

FM-PaCS-MD では、フローマッチング（FM）を使って各サイクルの候補から 1 フレームを選びます。

各サイクルの開始時に、FM-Guidance がリガンドの各重原子の移動方向を 1 回だけ予測します。モデルの時刻は毎回 `t = 0` です。OpenMM は FM によるバイアス力を加えずに MD を実行します。

PaCS-Q はタンパク質を基準に各フレームを開始構造に重ね、リガンド重原子の変位を予測ベクトル場に射影します。射影の値が最大のフレームが次の出発点になります。選択にはポケットの座標も結合時の参照構造も必要ありません。

[5TI7 の実行例](../../../docs/5ti7.md)では事前学習済みモデルと入力ファイルをまとめて入手できます。

### FM 設定ファイルの作成

```bash
pacs_q_tool init fm --engine openmm -o fm.yaml
```

**ESM-2 埋め込みの指定**　事前学習済みモデルと微調整済みモデルで同じ埋め込みを使えます。

- `PACSQ_ESM_CACHE` でキャッシュの場所を指定します。既定は `$XDG_CACHE_HOME/pacsq/esm2_t33_650M_UR50D` で、`XDG_CACHE_HOME` が未設定なら `~/.cache/pacsq/esm2_t33_650M_UR50D` です。ファイル名は各鎖のアミノ酸配列の SHA-256 に `.pt` を付けたものです。
- 未計算の配列には `PACSQ_ESM_WEIGHTS` でローカルの ESM-2 650M の重みを指定します。YAML の `esm_cache` と `esm_weights` は環境変数より優先されます。
- 計算済みのテンソルを直接渡すには `embeddings` を使います。受容体の鎖の順に、各鎖の残基数 × 1,280 のテンソルを用意します。

### 事前学習済みモデルを使う

1. AMBER トポロジー、対応する初期状態、リガンド 1 分子の SDF、事前学習済みのチェックポイントを用意します。SDF には結合と立体化学を正しく記述します。予測には MD 中のリガンド座標を使うため、SDF の配座を初期構造に重ねる必要はありません。
2. `protein_selection` でタンパク質の鎖全体を、`ligand_selection` で非共有結合性リガンド 1 残基の全原子を選びます。各タンパク質残基の主鎖原子（N、CA、C）に欠損や重複がないことを確認します。
3. 準備後に `fm_cache/…/atom_map.json` で SDF とトポロジーの原子の対応を確認します。元素、結合、立体化学から化学的に異なる原子を区別できない場合は、`mapping` を指定します。

既存のグラフを使う場合は、`graph`、`graph_ligand`、`mapping` に対応する 3 ファイルを指定します。

`fm.yaml` に入力パス、原子の選択式、デバイスを設定してから、以下のコマンドで系を準備し、計算を始めます。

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

### 微調整したモデルを使う

[FM-Guidance での微調整](../../fm-guidance/docs/finetuning.md)を終えたら、`checkpoint` を学習後のファイルに変更し、`output.directory` に別の保存先を指定します。TA-M2 には `weights: raw`、事前学習済みの epoch 400 モデルには `weights: ema` を使います。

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

### 距離や RMSD も記録する

`observables` で指定した値は `progress.dat` に記録され、フレームの選択には影響しません。次の例では、ポケットまでの距離と参照構造に対するリガンドの RMSD を記録します。残基番号、原子名、参照構造の原子順を対象に合わせてください。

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

## 8. 結果の読み方と計算の再開

`progress.dat` のサイクル 0 は入力構造です。FM の射影は各サイクルの出発点からの変位で決まるため、サイクル 0 では `nan` と表示されます。経路全体で距離や RMSD の変化を追うには `observables` を使います。

- `Aggregate_MD_ps` は全候補の合計計算時間（サイクル数 × 候補数 × 1 本あたりの長さ）です。選択した経路の時間は、結合後の `analysis/frame_metadata.csv` の `selected_path_ps` で確認します。
- `cycles/` の各サイクルに、全候補のスコア、選択したフレームまでの軌道、および再開用の `selected_restart.npz` が保存されます。

中断後は元の入力と設定で `--resume` を付けて実行します。最後に完了したサイクルから全系の座標、速度、周期セルを復元し、途中のサイクルを同じ乱数シードでやり直します。延長するには `sampling.cycles` を希望する総サイクル数に増やします。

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

**距離による選択**

```bash
pacs_q_md --config examples/distance.yaml --resume
```

**FM による選択**

```bash
pacs_q_fm --config fm.yaml --resume
```

## 9. 軌道の結合と可視化

結果ディレクトリでコマンドを実行するか、`--run-dir` でその場所を指定します。`merge` は初期構造に各サイクルの選択フレームまでの軌道を順に連結し、境界で重複するフレームを除きます。周期境界をまたぐ分子は最小イメージ規約に従ってつなぎ直します。フレーム間で分子の移動を追えるよう、保存間隔は十分短くします。

`analysis/merged_topology.pdb` と `analysis/merged.dcd` を組み合わせて読み込みます。各フレームがどのサイクルのどの候補に由来するかは `analysis/frame_metadata.csv` で確認できます。

```bash
pacs_q_tool status
pacs_q_tool merge
pacs_q_tool vmd
```

結果ディレクトリで VMD を開き、Tk Console でスクリプトを読み込みます。

```tcl
source v.vmd
```

一時ファイルを確認し、削除する場合は `pacs_q_tool clean` を実行します。

```bash
pacs_q_tool clean --dry-run
```

## 10. 軌道から水とイオンを除く

水とイオンは既定で軌道に含まれます。保存時に除く場合は `output` で指定します。

- `strip_water: true` で水として認識された残基を除きます。
- `strip_ions: true` を使う場合は、除くイオンの残基名を `removable_ions` に列挙します。構造を支える金属イオンはリストに含めないでください。

保存時に除いた原子は、後で軌道に戻せません。解析用の軌道だけを軽くするには、`merge` に `--strip-water`、または `--strip-ions` と `--removable-ion` を指定します。どちらの場合も、CV の計算と再開用データには全系を使います。

```bash
pacs_q_md --config examples/stripped.yaml
pacs_q_tool merge --run-dir examples/results_stripped --strip-water --strip-ions --removable-ion 'Na+'
pacs_q_tool vmd --run-dir examples/results_stripped
```

## 11. トラブルシューティング

- **`Required optional dependency not installed`** — 第 2 章で該当するパッケージをインストールし、`pacs_q_tool check` を再実行します。
- **YAML のキーやエンジン名が認識されない** — `pacs_q_tool init` で同じ選択方法とエンジンのひな形を作り、設定を比較します。
- **CUDA の初期化エラー、メモリ不足** — ドライバー、GPU 番号、空きメモリを確認します。CPU を使う場合は、OpenMM の `engine.platform.name` に `CPU`、FM の `selection.device` に `cpu` を指定します。
- **ESM 埋め込みが見つからない** — `esm_cache` に該当配列のファイルがあるか確認するか、`esm_weights` でローカルの重みを指定します。
- **重みの種類を判定できない** — チェックポイントに合わせて `weights` に `ema` または `raw` を指定します。
- **原子の対応付けに失敗する** — SDF の結合と立体化学、リガンド残基の選択範囲、タンパク質の主鎖原子（N、CA、C）を確認します。複数の対応が残る場合は `mapping` で指定します。
- **周期境界下で中心が定まらない** — 参照原子群を 1 つの面や近接した原子の集まりに絞り、周期セルの形状と大きさを確認します。
- **原子数が一致しない** — DCD と同じ `merge` で作成した PDB を読み込みます。
- **再開時にハッシュやバージョンが一致しない** — 実行時の入力とソフトウェアに戻すか、別の結果ディレクトリで新しく計算を始めます。

## 12. 1.x からの移行

1.x で始めた計算は元のバージョンで再開します。選択履歴が `sum-all.sh` にすべて残っている場合は、`pacs_q_tool merge` で旧形式の軌道を結合できます。

- `-md` は AMBER 入力、`-qm` は QM/MM 入力、`-r` は RMSD の参照構造を指定します。距離を使うときは結合に `-m b`、解離に `-m u` を使います。
- 旧形式の OpenMM 設定は `-cf` で読み込みます。`temperature`、`pressure`、`timestep`、`friction`、`steps`、`traj_interval` を同じ階層に記述します。
- 2.x の計算を延長するには、`--resume -cy N` で総サイクル数を指定するか、`--rerun -cy N` で追加するサイクル数を指定します。
- 軌道の結合には `cpp.sh` に代わって `pacs_q_tool merge`、一時ファイルの削除には `clean.sh` に代わって `pacs_q_tool clean` を使います。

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

## 13. ソフトウェアの引用方法

ソフトウェアは [FlowGuidedSampling](../../../CITATION.cff) として引用し、PaCS-Q については以下の 2 報を引用してください。FM-PaCS-MD を使用した場合は、[手法を報告した論文](../../../README.md#citation)も引用してください。

- [PaCS-Q · J. Chem. Theory Comput.](https://doi.org/10.1021/acs.jctc.5c00169)
- [PaCS-Q · J. Chem. Inf. Model.](https://doi.org/10.1021/acs.jcim.5c00936)

[PaCS-Q の参考文献](../CITATION.cff) · [外部ソフトウェアのライセンス](../THIRD_PARTY_NOTICES.md)
