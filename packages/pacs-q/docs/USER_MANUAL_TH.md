# PaCS-Q 2.0.0 · คู่มือผู้ใช้

[English](USER_MANUAL_EN.md) | [日本語](USER_MANUAL_JA.md) | [简体中文](USER_MANUAL_ZH.md) | [ภาษาไทย](USER_MANUAL_TH.md)

## 1. การทำงานของ PaCS-Q

ในแต่ละรอบ PaCS-Q จำลองพลวัตเชิงโมเลกุล (MD) ช่วงสั้น ๆ หลายวิถีจากโครงสร้างตั้งต้นเดียวกัน จากนั้นจะจัดอันดับเฟรมที่บันทึกไว้ทั้งหมดตามค่าตัวแปรรวม (CV) แล้วเลือกหนึ่งเฟรมเป็นจุดเริ่มต้นของรอบถัดไป

- `pacs_q_md` รัน MD แบบคลาสสิกด้วย OpenMM หรือ AMBER
- `pacs_q` รัน QM/MM MD ด้วย `sander` หรือ `sander.MPI` ของ AMBER
- `pacs_q_fm` รัน FM-PaCS-MD ด้วย OpenMM
- `pacs_q_tool` สร้างและตรวจไฟล์ตั้งค่า ดูความคืบหน้า และรวมวิถี

หากต้องการใช้แรงดึงลิแกนด์ระหว่างการจำลอง MD ให้ใช้ [FM-SMD](../../fm-smd/README.md)

## 2. การติดตั้ง

[ตัวติดตั้ง FlowGuidedSampling](../../../docs/installation.md) จะติดตั้ง PaCS-Q, FM-Guidance และ FM-SMD พร้อมกับ OpenMM เมื่อเปิดใช้งานสภาพแวดล้อมเสมือนแล้ว ให้ไปที่หัวข้อ 3

หากต้องการติดตั้ง PaCS-Q แยกต่างหาก ให้ใช้ Python 3.10 ขึ้นไปบนระบบ POSIX ที่รองรับการล็อกไฟล์ เข้าไปที่ `packages/pacs-q` แล้วเลือกตามงานที่จะรัน

- AMBER — เพิ่มตำแหน่งโปรแกรมของ AMBER หรือ AmberTools ใน `PATH` หากใช้ MPI ให้ติดตั้งตัวเรียกใช้ MPI ด้วย
- MD แบบคลาสสิกบน OpenMM — เลือก `.[openmm]`
- FM-PaCS-MD — ใช้ Python 3.11 ขึ้นไปและเลือก `.[fm]` ติดตั้ง `torch-cluster` และ `torch-scatter` รุ่นที่เข้ากับ PyTorch ที่ใช้

### สร้างสภาพแวดล้อมเสมือน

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

## 3. ลองเลือกเฟรมตามระยะทาง

เปิดใช้งานสภาพแวดล้อมเสมือนแล้วรันคำสั่งใน `packages/pacs-q` ตัวอย่าง `examples/distance.yaml` ใช้ OpenMM จำลองระบบ 6 อะตอมเป็นเวลา 2 รอบ รอบละ 2 วิถี ในแต่ละรอบ PaCS-Q จะเลือกเฟรมที่จุดศูนย์กลางของอะตอมสองกลุ่มอยู่ใกล้กันที่สุด

ดูระยะทางในแต่ละรอบได้ที่ `examples/results_distance/progress.dat` หลังจากรัน `merge` ให้เปิด `analysis/merged_topology.pdb` คู่กับ `analysis/merged.dcd` ในโฟลเดอร์ผลลัพธ์เดียวกันเพื่อดูเส้นทางที่เลือกไว้

```bash
pacs_q_tool check examples/distance.yaml
pacs_q_md --config examples/distance.yaml
pacs_q_tool status --run-dir examples/results_distance
pacs_q_tool merge --run-dir examples/results_distance
```

## 4. สร้างไฟล์ตั้งค่า YAML

ใช้ `pacs_q_tool list` เพื่อดูวิธีเลือกเฟรม และ `info` เพื่อดูพารามิเตอร์ของแต่ละวิธี สร้างไฟล์ต้นแบบด้วย `init` แทนที่ `REQUIRED` ด้วยพาธไฟล์หรือนิพจน์เลือกอะตอม แล้วตรวจด้วย `check` พาธสัมพัทธ์เริ่มจากโฟลเดอร์ที่เก็บไฟล์ YAML

- **คีย์** ช่องที่มี `*` ในตารางต้องระบุค่า ส่วน `null` หมายถึงให้โปรแกรมกำหนดค่าเองหรือปิดตัวเลือกนั้น ขึ้นอยู่กับพารามิเตอร์ ใช้เฉพาะคีย์ที่กำหนดไว้และอย่าใส่คีย์ซ้ำ
- **การจำลอง** เลือกเอนจินด้วย `engine.type` และวิธีเลือกเฟรมด้วย `selection.type` ระบุความยาวของแต่ละวิถีใน `md_length_ps` กำหนดช่วงเวลาเขียนผลให้ตรงกับจำนวนก้าวการอินทิเกรตเต็มก้าว และให้ระยะเวลาของแต่ละวิถีหารด้วยช่วงเวลาบันทึกเฟรมลงตัว
- **กลุ่มอะตอม** ใช้นิพจน์ของ MDAnalysis, AMBER mask ที่ขึ้นต้นด้วย `:`, `@` หรือ `!` หรือรายการดัชนีอะตอมที่เริ่มนับจาก 0 เรียงตามลำดับที่ต้องการ
- **การเปลี่ยนค่าจากบรรทัดคำสั่ง** เมื่อใช้ร่วมกับ `--config` ค่าที่ระบุใน `-cy`, `-cd`, `-p`, `-c` และ `-d` จะมีผลแทนค่าใน YAML ส่วนตัวเลือกแบบเดิม เช่น `-cf` ดูได้ในบทที่ 12

ไฟล์ต้นแบบ FM กำหนดความยาววิถีละ 10 ps บันทึกเฟรมทุก 0.2 ps และใช้ NVT ที่สัมประสิทธิ์แรงเสียดทาน 2 ps⁻¹

```bash
pacs_q_tool list
pacs_q_tool info distance
pacs_q_tool init distance --engine openmm -o distance.yaml
```

กรอกข้อมูลที่จำเป็นใน `distance.yaml` แล้วตรวจสอบการตั้งค่า

```bash
pacs_q_tool check distance.yaml
```

### `system`

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
|---|---|---|---|---|
| `topology` | `str` | `*` | — | — |
| `coordinates` | `str` | `*` | — | — |

### `sampling`

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
|---|---|---|---|---|
| `cycles` | `int` | `100` | — | ≥ 1 |
| `candidates` | `int` | `5` | — | ≥ 1 |
| `md_length_ps` | `int / float` | `100.0` | ps | ≥ 1e-05 |
| `seed_protocol` | `str` | `"pacsq_v2"` | — | pacsq_v2, manuscript |
| `system_id` | `str` | `null` | — | — |
| `replica` | `int` | `null` | — | ≥ 1 |

### `output`

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
|---|---|---|---|---|
| `directory` | `str` | `"results"` | — | — |
| `trajectory_interval_ps` | `int / float` | `2.0` | ps | ≥ 1e-05 |
| `energy_interval_ps` | `int / float` | `null` | ps | ≥ 1e-05 |
| `checkpoint_interval_ps` | `int / float` | `null` | ps | ≥ 1e-05 |
| `strip_water` | `bool` | `false` | — | — |
| `strip_ions` | `bool` | `false` | — | — |
| `removable_ions` | `list` | `[]` | — | — |

## 5. วิธีเลือกเฟรม

เลือก CV หนึ่งตัวสำหรับจัดอันดับเฟรมในแต่ละงาน แล้วตั้งค่า `selection.objective` ตามเกณฑ์ที่ต้องการ

- `minimize` เลือกเฟรมที่มีค่า CV ต่ำสุด
- `maximize` เลือกเฟรมที่มีค่า CV สูงสุด ใช้ค่านี้เสมอเมื่อเลือกด้วย FM
- `target` เลือกเฟรมที่มีค่า CV ใกล้กับค่า `target` ที่กำหนดที่สุด สำหรับ CV ที่มีคาบ ให้ระบุ `period` ในหน่วยเดียวกับ CV ได้

หากต้องการบันทึกค่า CV อื่นไปพร้อมกัน ให้ดู `observables` ในบทที่ 7

### ระยะทาง · `distance`

วัดระยะทาง (Å) ระหว่างจุดศูนย์กลางของ `group1` กับ `group2` กำหนด `center1` และ `center2` แยกกันได้ โดยเลือกจุดศูนย์กลางมวล (`mass`) หรือจุดศูนย์กลางเรขาคณิต (`geometry`) ใช้ `minimize` เพื่อให้สองกลุ่มเข้าใกล้กัน หรือ `maximize` เพื่อให้ห่างกัน ในระบบแบบคาบ โปรแกรมจะต่อโมเลกุลที่ข้ามขอบเซลล์เข้าด้วยกันก่อนวัดระยะถึงภาพที่ใกล้ที่สุด

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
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

วัดความเบี่ยงเบนของ `group` จากโครงสร้างอ้างอิง `reference` ด้วยค่า RMSD (Å) ตามค่าเริ่มต้น โปรแกรมจะซ้อนทับ `group` แบบวัตถุแข็งเกร็งโดยให้น้ำหนักอะตอมเท่ากัน

หากต้องการวัด RMSD ของลิแกนด์หลังซ้อนทับโปรตีน ให้เลือกตัวลิแกนด์ใน `group` แล้วระบุอะตอมโปรตีนที่ตรงกันใน `alignment` และ `reference_alignment` ใช้ `reference_group` หากต้องเลือกอะตอมลิแกนด์ในโครงสร้างอ้างอิงด้วยนิพจน์ที่ต่างกัน ตรวจให้ชื่อและลำดับอะตอมตรงกัน รวมถึงอะตอมที่สมมูลกันด้วยสมมาตร ใช้ `fit: false` เมื่อพิกัดอยู่ในกรอบอ้างอิงเดียวกันแล้วเท่านั้น

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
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

### จำนวนคู่สัมผัส · `contact`

นับคู่ระหว่างสองกลุ่มที่มีระยะห่างไม่เกิน `cutoff_A` ใช้ `pairs: atom` เพื่อนับคู่อะตอม หรือ `pairs: residue` เพื่อนับคู่เรซิดิว แม้เรซิดิวสองตัวจะสัมผัสกันหลายตำแหน่งก็นับเป็นหนึ่งคู่ โปรแกรมไม่นับคู่ซ้ำหรือการจับคู่กับตัวเอง และใช้หลักภาพใกล้สุดในระบบแบบคาบ

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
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

### รัศมีไจเรชัน · `rg`

รัศมีไจเรชัน (Å) บอกว่าอะตอมใน `group` กระจายตัวรอบจุดศูนย์กลางมากเพียงใด ค่ายิ่งน้อย โครงสร้างยิ่งกะทัดรัด ใช้ `center: mass` เพื่อถ่วงน้ำหนักตามมวล หรือ `center: geometry` เพื่อให้น้ำหนักอะตอมเท่ากัน หากเลือกหลายโมเลกุลในระบบแบบคาบ ให้เลือกกลุ่มที่อยู่ใกล้กันจนระบุภาพคาบร่วมกันได้ชัดเจน

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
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

### พื้นที่ผิวที่ตัวทำละลายเข้าถึงได้ · `sasa`

คำนวณพื้นที่ผิวของ `group` ที่ตัวทำละลายเข้าถึงได้ (SASA, Å²) ด้วยวิธี Shrake–Rupley ค่าเริ่มต้นใช้โพรบรัศมี 1.4 Å และกระจายจุด 240 จุดบนผิวทรงกลมของแต่ละอะตอมตามแบบฟีโบนัชชี

ตามค่าเริ่มต้น โปรแกรมจะพิจารณาการบดบังผิวจากอะตอมในกลุ่มเป้าหมายและทุกอะตอมที่ไม่ใช่น้ำ หากต้องการรวมน้ำที่เป็นตัวทำละลายด้วย ให้ตั้ง `occluders: all` โปรแกรมจะคำนวณ SASA ก่อนตัดน้ำหรือไอออนออกจากวิถี

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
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

**รัศมีอะตอม (Å)** · H 1.20, C 1.70, N 1.55, O 1.52, F 1.47, Na 2.27, Mg 1.73, P 1.80, S 1.80, Cl 1.75, K 2.75, Ca 2.31, Mn 1.97, Fe 1.94, Co 1.92, Ni 1.63, Cu 1.40, Zn 1.39, Se 1.90, Br 1.85, I 1.98

### ระยะทางแบบมีเครื่องหมาย · `signed_distance`

ฉายเวกเตอร์จากจุดอ้างอิงไปยังจุดศูนย์กลางของ `group` บนแกน `axis` ที่ปรับความยาวเป็นหนึ่งหน่วย ผลลัพธ์มีหน่วยเป็น Å เลือกจุดอ้างอิงเพียงแบบเดียว ระหว่างจุดศูนย์กลางของกลุ่ม `reference` กับจุดคงที่ `reference_point_A` เครื่องหมายของระยะทางจะเปลี่ยนเมื่อกลุ่มเป้าหมายข้ามระนาบที่ผ่านจุดอ้างอิงและตั้งฉากกับแกน

ในระบบแบบคาบ โปรแกรมจะติดตามตำแหน่งของกลุ่มเป้าหมายและจุดอ้างอิงแยกกันแม้เมื่อรันงานต่อ สำหรับเยื่อหุ้ม ให้เลือกแกนของแลตทิซส่วนกลับที่ตั้งฉากกับเยื่อหุ้ม ทิศของ `axis` คงที่ จึงไม่เปลี่ยนตามความเอียงของเยื่อหุ้ม

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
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

หากต้องการศึกษาการผ่านเยื่อหุ้ม ให้ระบุไฟล์ของระบบเยื่อหุ้มที่เติมตัวทำละลายแล้วใน `examples/membrane.yaml` เลือกอะตอมที่อยู่ในระนาบเดียวกันเป็นกลุ่มอ้างอิง และบันทึกเฟรมถี่พอที่จะติดตามการเคลื่อนที่ผ่านเยื่อหุ้มได้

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

### การฉายบนสนามเวกเตอร์ FM · `fm`

ให้ `V` เป็นสนามเวกเตอร์ที่โมเดลทำนาย `D` เป็นการกระจัดของอะตอมหนักในลิแกนด์ และ `N` เป็นจำนวนอะตอมหนัก คะแนนการฉาย (Å) คำนวณจาก `S = dot(V,D)/(sqrt(N)*norm(V))` โดยวัดการกระจัดหลังซ้อนทับสายหลักของโปรตีนโดยไม่ซ้อนทับลิแกนด์แยกอีกครั้ง

ใช้ `objective: maximize` โปรแกรมจะเลือกเฟรมที่ได้คะแนนสูงสุด แม้ทุกเฟรมจะมีคะแนนไม่เกินศูนย์

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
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

ดูตัวอย่างการตั้งค่าโมเดลที่ฝึกไว้แล้วและโมเดลที่ปรับจูนในหัวข้อ 7

## 6. ตั้งค่าเอนจิน MD

**OpenMM** เลือกเอนเซมเบิลและวิธีอินทิเกรตใน `engine.simulation` ใช้ `verlet` สำหรับ NVE และ `langevin` หรือ `langevin_middle` สำหรับ NVT และ NPT เมื่อใช้ NPT ให้คำนวณอันตรกิริยาแบบไม่เกิดพันธะภายใต้เงื่อนไขขอบเขตแบบคาบ ค่าเริ่มต้นของความดันคือ 1 bar โดยบารอสแตตแบบมอนติคาร์โลจะลองปรับปริมาตรทุก 25 ก้าว หากใช้ PME ให้กำหนดระยะตัดให้เหมาะกับขนาดเซลล์

- ตั้ง `engine.platform.name` เป็น `CUDA` หรือ `OpenCL` สำหรับ GPU และ `CPU` หรือ `Reference` สำหรับ CPU ระบุหมายเลข GPU เป็นข้อความ เช่น `device_index: "0"`
- เลือกความเร็วที่ใช้กับโครงสร้างตั้งต้นด้วย `initial_velocities` และความเร็วเมื่อเริ่มแต่ละวิถีด้วย `candidate_velocities` ค่า `input` ใช้ความเร็วที่มีอยู่ ส่วน `thermal` สุ่มความเร็วตามอุณหภูมิที่กำหนด ค่า `random_seed` ควบคุมการสุ่มความเร็ว การอินทิเกรต และการควบคุมความดัน

**AMBER และ QM/MM** ระบุโปรแกรมใน `executable` และไฟล์อินพุต AMBER ใน `md_input` ตั้ง `md_length_ps` ให้เท่ากับ `nstlim × dt` และ `trajectory_interval_ps` ให้เท่ากับ `ntwx × dt` ตัวอย่าง QM/MM ใช้ `sander`

### `engine.type: openmm`

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
|---|---|---|---|---|
| `random_seed` | `int` | `20261201` | — | ≥ 1 |

#### `engine.simulation`

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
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

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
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

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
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

| คีย์ | ชนิด | ค่าเริ่มต้น | หน่วย | ช่วงหรือตัวเลือก |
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

## 7. รัน FM-PaCS-MD ด้วย PaCS-Q

FM-PaCS-MD ใช้ทิศทางการเคลื่อนที่ที่ทำนายด้วย flow matching (FM) เพื่อเลือกเฟรมเริ่มต้นของรอบถัดไป

เมื่อเริ่มแต่ละรอบ FM-Guidance จะทำนายทิศทางการเคลื่อนที่ของอะตอมหนักแต่ละอะตอมในลิแกนด์เพียงครั้งเดียว โดยตั้งเวลาของโมเดลไว้ที่ `t = 0` ทุกครั้ง จากนั้น OpenMM จะรัน MD โดยไม่เพิ่มแรงไบแอสจาก FM

PaCS-Q จัดแนวโปรตีนในแต่ละเฟรมให้ซ้อนกับโปรตีนในโครงสร้างต้นรอบ แล้วฉายการกระจัดของอะตอมหนักในลิแกนด์ลงบนสนามเวกเตอร์ที่ทำนายไว้ เฟรมที่มีค่าฉายสูงสุดจะเป็นจุดเริ่มต้นของรอบถัดไป การเลือกเฟรมนี้ไม่ต้องระบุพิกัดของบริเวณจับหรือท่าจับอ้างอิง

[ตัวอย่าง 5TI7](../../../docs/5ti7.md) มีโมเดลที่ฝึกไว้แล้วและไฟล์อินพุตพร้อมใช้

### สร้างไฟล์ตั้งค่า FM

```bash
pacs_q_tool init fm --engine openmm -o fm.yaml
```

**เวกเตอร์ฝังตัวของ ESM-2** ใช้ชุดเดียวกันได้ทั้งกับโมเดลที่ฝึกไว้ล่วงหน้าและโมเดลที่ปรับจูนแล้ว

- ระบุตำแหน่งแคชด้วย `PACSQ_ESM_CACHE` ค่าเริ่มต้นคือ `$XDG_CACHE_HOME/pacsq/esm2_t33_650M_UR50D` หากไม่ได้ตั้ง `XDG_CACHE_HOME` โปรแกรมจะใช้ `~/.cache/pacsq/esm2_t33_650M_UR50D` ชื่อไฟล์คือค่า SHA-256 ของลำดับกรดอะมิโนแต่ละสายตามด้วย `.pt`
- หากยังไม่ได้คำนวณเวกเตอร์สำหรับลำดับที่ใช้ ให้ระบุไฟล์น้ำหนัก ESM-2 650M ในเครื่องด้วย `PACSQ_ESM_WEIGHTS` ค่า `esm_cache` และ `esm_weights` ใน YAML มีผลเหนือค่าตัวแปรสภาพแวดล้อม
- หากมีเทนเซอร์ที่คำนวณไว้แล้ว ให้ระบุไฟล์ใน `embeddings` เรียงเทนเซอร์ตามลำดับสายของโปรตีนตัวรับ โดยแต่ละสายมีขนาดจำนวนเรซิดิว × 1,280

### ใช้โมเดลที่ฝึกไว้ล่วงหน้า

1. เตรียมไฟล์โทโพโลยี AMBER สถานะตั้งต้นที่ตรงกัน ไฟล์ SDF ของลิแกนด์หนึ่งโมเลกุล และเช็กพอยต์ที่ฝึกไว้ล่วงหน้า ตรวจพันธะและสเตอริโอเคมีใน SDF โมเดลใช้พิกัดลิแกนด์จาก MD โดยตรง จึงไม่ต้องซ้อนโครงสร้างใน SDF ให้ตรงกับโครงสร้างตั้งต้น
2. ใช้ `protein_selection` เลือกโปรตีนให้ครบทั้งสาย และ `ligand_selection` เลือกอะตอมทั้งหมดของลิแกนด์หนึ่งเรซิดิวที่ไม่ได้เชื่อมกับโปรตีนด้วยพันธะโคเวเลนต์ ตรวจว่าแต่ละเรซิดิวของโปรตีนมีอะตอมสายหลัก N, CA และ C ครบและไม่ซ้ำ
3. หลังเตรียมระบบ ให้ตรวจการจับคู่อะตอมระหว่าง SDF กับโทโพโลยีใน `fm_cache/…/atom_map.json` หากข้อมูลธาตุ พันธะ และสเตอริโอเคมียังแยกอะตอมที่ต่างกันทางเคมีไม่ได้ ให้ระบุ `mapping` เอง

หากมีกราฟที่เตรียมไว้แล้ว ให้ระบุไฟล์ `graph`, `graph_ligand` และ `mapping` จากชุดเดียวกัน

ระบุพาธไฟล์ กลุ่มอะตอม และอุปกรณ์ใน `fm.yaml` แล้วเตรียมระบบและเริ่มสุ่มตัวอย่างด้วยคำสั่งด้านล่าง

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

### ใช้โมเดลที่ปรับจูนแล้ว

หลัง[ปรับจูนโมเดลด้วย FM-Guidance](../../fm-guidance/docs/finetuning.md) ให้เปลี่ยน `checkpoint` เป็นไฟล์ที่ได้จากการฝึก และตั้ง `output.directory` เป็นโฟลเดอร์ใหม่ ใช้ `weights: raw` สำหรับ TA-M2 และ `weights: ema` สำหรับโมเดลที่ฝึกล่วงหน้าถึง epoch 400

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

### บันทึกระยะทางและ RMSD เพิ่มเติม

ค่าที่ระบุใน `observables` จะถูกบันทึกลงใน `progress.dat` โดยไม่มีผลต่อการเลือกเฟรม ตัวอย่างนี้บันทึกระยะถึงบริเวณจับและค่า RMSD ของลิแกนด์เทียบกับโครงสร้างอ้างอิง ปรับหมายเลขเรซิดิว ชื่ออะตอม และลำดับอะตอมในโครงสร้างอ้างอิงให้ตรงกับระบบที่ใช้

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

## 8. อ่านผลและรันงานต่อ

รอบที่ 0 ใน `progress.dat` คือโครงสร้างที่ใช้เริ่มงาน ค่าฉาย FM คำนวณจากการกระจัดเทียบกับจุดเริ่มต้นของแต่ละรอบ จึงแสดงเป็น `nan` ที่รอบ 0 หากต้องการติดตามระยะทางหรือ RMSD ตลอดเส้นทาง ให้กำหนด `observables`

- `Aggregate_MD_ps` คือเวลาจำลองรวมของทุกวิถี (จำนวนรอบ × จำนวนวิถีต่อรอบ × ระยะเวลาต่อวิถี) ส่วนเวลาตามเส้นทางที่เลือก ดูได้หลังรวมวิถีที่คอลัมน์ `selected_path_ps` ใน `analysis/frame_metadata.csv`
- โฟลเดอร์ย่อยของแต่ละรอบใน `cycles/` เก็บคะแนนของทุกเฟรม วิถีจนถึงเฟรมที่เลือก และไฟล์ `selected_restart.npz` สำหรับรันต่อ

หากงานหยุดกลางคัน ให้รันด้วยอินพุตและการตั้งค่าเดิมพร้อม `--resume` โปรแกรมจะโหลดพิกัด ความเร็ว และเซลล์ของทั้งระบบจากรอบล่าสุดที่เสร็จแล้ว จากนั้นจะเริ่มรอบที่ค้างไว้ใหม่ด้วยค่าเริ่มต้นของตัวสร้างเลขสุ่มเดิม หากต้องการเพิ่มจำนวนรอบ ให้เปลี่ยน `sampling.cycles` เป็นจำนวนรอบรวมที่ต้องการ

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

**ตัวอย่างการเลือกตามระยะทาง**

```bash
pacs_q_md --config examples/distance.yaml --resume
```

**ตัวอย่าง FM**

```bash
pacs_q_fm --config fm.yaml --resume
```

## 9. รวมวิถีและแสดงผล

รันคำสั่งในโฟลเดอร์ผลลัพธ์หรือระบุตำแหน่งด้วย `--run-dir` คำสั่ง `merge` เริ่มจากโครงสร้างตั้งต้นแล้วต่อวิถีของแต่ละรอบจนถึงเฟรมที่เลือก โดยตัดเฟรมซ้ำตรงรอยต่อออก เมื่อโมเลกุลข้ามขอบเซลล์ โปรแกรมจะต่อวิถีให้ต่อเนื่องตามหลักภาพใกล้สุด ควรบันทึกเฟรมถี่พอที่จะติดตามการเคลื่อนที่ข้ามขอบเซลล์ได้

เปิด `analysis/merged_topology.pdb` คู่กับ `analysis/merged.dcd` ดูว่าแต่ละเฟรมมาจากรอบและวิถีใดได้ใน `analysis/frame_metadata.csv`

```bash
pacs_q_tool status
pacs_q_tool merge
pacs_q_tool vmd
```

เปิด VMD ในโฟลเดอร์ผลลัพธ์ แล้วโหลดสคริปต์ใน Tk Console

```tcl
source v.vmd
```

ดูรายชื่อไฟล์ชั่วคราวด้วยคำสั่งด้านล่าง หากต้องการลบไฟล์ในรายการ ให้รัน `pacs_q_tool clean`

```bash
pacs_q_tool clean --dry-run
```

## 10. ตัดน้ำและไอออนออกจากวิถี

ตามค่าเริ่มต้น วิถีที่บันทึกจะมีทั้งน้ำและไอออน หากต้องการตัดออกตอนบันทึก ให้ตั้งค่าใน `output`

- `strip_water: true` ตัดเรซิดิวที่โปรแกรมระบุว่าเป็นน้ำ
- เมื่อใช้ `strip_ions: true` ให้ใส่ชื่อเรซิดิวของไอออนที่จะตัดออกใน `removable_ions` โดยเว้นไอออนโลหะที่ช่วยคงโครงสร้างไว้

อะตอมที่ตัดออกตอนบันทึกจะกู้คืนจากวิถีภายหลังไม่ได้ หากต้องการลดขนาดเฉพาะไฟล์ที่ใช้วิเคราะห์ ให้ระบุ `--strip-water` หรือใช้ `--strip-ions` ร่วมกับ `--removable-ion` ตอนรัน `merge` ทั้งสองวิธียังคงใช้ข้อมูลทั้งระบบสำหรับคำนวณ CV และบันทึกสถานะสำหรับรันต่อ

```bash
pacs_q_md --config examples/stripped.yaml
pacs_q_tool merge --run-dir examples/results_stripped --strip-water --strip-ions --removable-ion 'Na+'
pacs_q_tool vmd --run-dir examples/results_stripped
```

## 11. แก้ปัญหาที่พบบ่อย

- **`Required optional dependency not installed`** — ติดตั้งแพ็กเกจที่ขาดตามบทที่ 2 แล้วรัน `pacs_q_tool check` อีกครั้ง
- **ไม่พบคีย์ YAML หรือชื่อเอนจิน** — ใช้ `pacs_q_tool init` สร้างไฟล์ต้นแบบสำหรับวิธีเลือกเฟรมและเอนจินเดียวกัน แล้วเทียบกับไฟล์ที่ใช้อยู่
- **เริ่ม CUDA ไม่ได้หรือหน่วยความจำไม่พอ** — ตรวจไดรเวอร์ หมายเลข GPU และหน่วยความจำที่ว่าง หากต้องการเปลี่ยนไปใช้ CPU ให้ตั้ง `engine.platform.name` เป็น `CPU` สำหรับ OpenMM และ `selection.device` เป็น `cpu` สำหรับ FM
- **ไม่พบเวกเตอร์ฝังตัวของ ESM** — ตรวจว่า `esm_cache` มีไฟล์ของลำดับกรดอะมิโนที่ใช้ หรือระบุไฟล์น้ำหนักในเครื่องด้วย `esm_weights`
- **ระบุชนิดของน้ำหนักไม่ได้** — ตั้ง `weights` เป็น `ema` หรือ `raw` ให้ตรงกับเช็กพอยต์
- **จับคู่อะตอมไม่สำเร็จ** — ตรวจพันธะและสเตอริโอเคมีใน SDF การเลือกเรซิดิวของลิแกนด์ให้ครบ และอะตอมสายหลักของโปรตีน (N, CA, C) หากยังจับคู่ได้หลายแบบ ให้ระบุ `mapping` เอง
- **หาจุดศูนย์กลางของกลุ่มในเซลล์แบบคาบไม่ได้** — จำกัดกลุ่มอ้างอิงให้อยู่ในระนาบเดียวหรืออยู่ใกล้กัน แล้วตรวจรูปทรงและขนาดเซลล์
- **จำนวนอะตอมไม่ตรงกัน** — ใช้ PDB ที่สร้างจากคำสั่ง `merge` ครั้งเดียวกับ DCD
- **ค่าแฮชหรือเวอร์ชันไม่ตรงกันเมื่อรันต่อ** — ใช้ไฟล์อินพุตและซอฟต์แวร์รุ่นเดิม หรือเริ่มงานใหม่ในโฟลเดอร์ผลลัพธ์อื่น

## 12. ย้ายจากเวอร์ชัน 1.x

หากเริ่มงานด้วย 1.x ให้ใช้เวอร์ชันเดิมรันต่อ ถ้า `sum-all.sh` ยังเก็บประวัติการเลือกเฟรมไว้ครบ ให้ใช้ `pacs_q_tool merge` รวมวิถีรูปแบบเดิมได้

- ระบุไฟล์อินพุต AMBER ด้วย `-md` ไฟล์อินพุต QM/MM ด้วย `-qm` และโครงสร้างอ้างอิงสำหรับ RMSD ด้วย `-r` เมื่อใช้ระยะทางเป็นเกณฑ์ ให้เลือก `-m b` สำหรับการจับและ `-m u` สำหรับการแยกออก
- โหลดการตั้งค่า OpenMM แบบเดิมด้วย `-cf` โดยเขียน `temperature`, `pressure`, `timestep`, `friction`, `steps` และ `traj_interval` ไว้ในระดับเดียวกัน
- เมื่อต้องการรันงานเวอร์ชัน 2.x ต่อ ใช้ `--resume -cy N` เพื่อกำหนดจำนวนรอบรวม หรือ `--rerun -cy N` เพื่อเพิ่มอีก N รอบ
- ใช้ `pacs_q_tool merge` แทน `cpp.sh` เพื่อรวมวิถี และ `pacs_q_tool clean` แทน `clean.sh` เพื่อลบไฟล์ชั่วคราว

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

## 13. การอ้างอิงซอฟต์แวร์

ให้ระบุชื่อซอฟต์แวร์ว่า [FlowGuidedSampling](../../../CITATION.cff) และอ้างอิงบทความทั้งสองเรื่องด้านล่างสำหรับ PaCS-Q หากใช้ FM-PaCS-MD โปรดอ้างอิง[บทความที่นำเสนอวิธีนี้](../../../README.md#citation) ด้วย

- [PaCS-Q · J. Chem. Theory Comput.](https://doi.org/10.1021/acs.jctc.5c00169)
- [PaCS-Q · J. Chem. Inf. Model.](https://doi.org/10.1021/acs.jcim.5c00936)

[เอกสารอ้างอิงของ PaCS-Q](../CITATION.cff) · [สัญญาอนุญาตของซอฟต์แวร์ภายนอก](../THIRD_PARTY_NOTICES.md)
