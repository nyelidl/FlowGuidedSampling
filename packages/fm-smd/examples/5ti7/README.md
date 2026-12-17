# Steer the 5TI7 ligand with FM-SMD

Use the [5TI7 walkthrough](../../../../docs/5ti7.md) to install
FlowGuidedSampling and download the model and equilibrated 5TI7–7CQ
complex. The example uses replica 1, the M2-Large epoch 400 EMA weights
and seed `838408704`.

## Set up a separate run directory

Start at the repository root with the environment active. These commands
reuse the GPU example's inputs and keep the results separate from the
1 ps walkthrough.

```sh
mkdir runs/5ti7-steering
cd runs/5ti7-steering
ln -s ../5ti7-cuda/inputs inputs
cp ../../packages/fm-smd/configs/smoke_test.yaml short.yaml
cp ../../packages/fm-smd/configs/manuscript_5ti7.yaml study.yaml
```

For a CPU installation, use `ln -s ../5ti7/inputs inputs` in place of the
GPU link. In each YAML file, set `guidance.device` to `cpu` and
`simulation.platform` to `CPU`.

## Pause at 10 ps and continue to 20 ps

```sh
fm-smd run --config short.yaml --stop-after-ps 10
fm-smd resume --config short.yaml --checkpoint results/smoke/chunk_00005000/checkpoint.chk
```

The first command stops at step 5,000. The second continues from that
checkpoint to step 10,000. Open both `trajectory.dcd` files in order with
`results/smoke/initial.pdb`. Each segment covers 10 ps and includes 50 frames.

## Run the 5 ns protocol

```sh
fm-smd run --config study.yaml
```

This run starts from the original equilibrated state and writes to
`results/5ti7/`. OpenMM uses a 2 fs time step at 300 K with a friction
coefficient of 2 ps⁻¹. The field updates every 1 ps. The restraint center
advances at 0.5 Å/ps with a spring constant of 50 kcal mol⁻¹ Å⁻².
See [Method and parameters](../../docs/METHOD.md) for the projection
and work calculations.

## Set the seed for another replica

Use that replica's equilibrated state and a separate output directory.
To obtain the seed used in the study, set `replica` to the replica number.

```python
from hashlib import sha256

replica = 1
key = f"5ti7_7CQ_A_201|{replica}|FM-SMD|20261207"
seed = 1 + int(sha256(key.encode()).hexdigest()[:8], 16) % 2147483646
print(seed)
```
