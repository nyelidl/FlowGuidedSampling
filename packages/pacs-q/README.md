# PaCS-Q 2.0.0

[English](docs/USER_MANUAL_EN.md) · [日本語](docs/USER_MANUAL_JA.md) · [简体中文](docs/USER_MANUAL_ZH.md) · [ภาษาไทย](docs/USER_MANUAL_TH.md)

PaCS-Q selects frames from short MD trajectories to start the next sampling cycle. In [FlowGuidedSampling](../../README.md), it runs **FM-PaCS-MD** using the atomic directions predicted by [FM-Guidance](../fm-guidance/README.md). You can also select frames by distance, contact count or other collective variables.

## Run your first two cycles

[Install FlowGuidedSampling](../../docs/installation.md) and activate the environment. From `packages/pacs-q`, run this six-atom OpenMM example. Each cycle selects the frame with the shortest distance between two groups of atoms.

```sh
pacs_q_tool check examples/distance.yaml
pacs_q_md --config examples/distance.yaml
pacs_q_tool merge --run-dir examples/results_distance
```

Open `examples/results_distance/progress.dat` to compare distances across cycles. To view the selected path, load `analysis/merged_topology.pdb` and `analysis/merged.dcd` from that results directory.

## Choose a sampling method

| Task | Example configuration | Run command |
|---|---|---|
| Follow a distance with OpenMM | [distance.yaml](examples/distance.yaml) | `pacs_q_md` |
| Count contacts | [contact.yaml](examples/contact.yaml) | `pacs_q_md` |
| Run classical AMBER | [amber.yaml](examples/amber.yaml) | `pacs_q_md` |
| Run AMBER QM/MM | [qmmm.yaml](examples/qmmm.yaml) | `pacs_q` |
| Run FM-PaCS-MD | [fm.yaml](examples/fm.yaml) | `pacs_q_fm` |

Use `pacs_q_tool list` to see all selection methods and `pacs_q_tool info distance` to inspect the distance parameters. To try FM-PaCS-MD with a pretrained model and prepared inputs, start with [5TI7](../../docs/5ti7.md).

[Developer guide](docs/DEVELOPER_GUIDE.md) · [Changelog](CHANGELOG.md) · [Cite FlowGuidedSampling](https://doi.org/10.26434/chemrxiv.15014108/v1) · [PaCS-Q papers](CITATION.cff)

[MIT license](LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md)
