# 5TI7 · two ways to select the next pose

These PaCS-Q runs compare distance-guided PaCS-MD with FM-PaCS-MD. At cycle 40 of the first pair, both methods placed the ligand close to the pocket center. The ligand RMSD from the crystal pose was **6.91 Å** with distance guidance and **0.66 Å** with FM-PaCS-MD.

![Two PaCS-MD traces for 5TI7. Pocket distances nearly converge in run 1, while ligand RMSDs diverge.](5ti7.svg)

[Download the 5TI7 movie](https://github.com/nyelidl/FlowGuidedSampling/releases/download/v1.0.0-beta.1/5ti7.mp4) to follow the first FM-PaCS-MD run through cycle 91. The chart above tracks both methods for all 100 cycles. Dots mark cycle 40.

## Compare the five pairs

- In replicate 1, FM-PaCS-MD reaches its minimum selected RMSD of **0.39 Å** at **cycle 91**, even though distance guidance brings the ligand closer to the pocket center.
- In replicate 2, distance guidance ends with the lower RMSD, **4.54 Å** versus **6.29 Å** for FM-PaCS-MD.
- Across all five starts, the median final ligand RMSD is **6.50 Å** for distance guidance and **2.75 Å** for FM-PaCS-MD.

From the repository root, use Python 3 to read the [recorded measurements](5ti7.csv) or save a static chart. Choose a replicate from 1 to 5 and a cycle from 1 to 100. The script uses only the standard library.

```bash
python3 examples/replay/replay.py
python3 examples/replay/replay.py --replica 1 --cycle 91
python3 examples/replay/replay.py --replica 2 --cycle 100 --svg replicate-2.svg
```

## How to read the movie

The RMSD readout updates at the end of each cycle. Each purple filament starts along the direction predicted for one ligand heavy atom. The model evaluated 116 displayed conformations at flow time zero. The curves beyond the atoms illustrate direction, while the ligand follows the recorded poses with smoothing between frames. The molecular structures were rendered in Blender Cycles.

## Measurements

The data come from the 10 ps PaCS-MD comparison in [Guiding enhanced sampling with local predictions from generative models](https://chemrxiv.org/doi/full/10.26434/chemrxiv.15014108/v1) (Fig. 4c, Fig. S3 and Table S2). [5TI7](https://www.rcsb.org/structure/5TI7), ligand 7CQ, was included in pretraining. Each pair started from the same configuration. Each method sampled five 10 ps branches per cycle, giving 5 ns of aggregate candidate MD per run.

The CSV contains one row per replicate and cycle. The columns beginning with `distance_` and `fm_` report each method's selected pose. The suffix `pocket_A` denotes ligand center of mass to pocket center distance. The suffix `rmsd_A` denotes ligand heavy-atom RMSD from the crystal pose after protein alignment. Both measurements are in ångströms. Follow the traces to see when the selected ligand moves away from the pocket and when it returns.
