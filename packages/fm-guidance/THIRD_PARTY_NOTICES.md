# Third-party notices

The [MIT license](LICENSE) covers the original FM-Guidance code in FlowGuidedSampling. The following components retain their own copyright notices and licenses.

## Code included in FM-Guidance

- **DiffDock** supplies model layers, molecular graph processing and torsion routines. See the [MIT notice](LICENSES/DiffDock.MIT.txt) and the [2023](https://github.com/gcorso/DiffDock/tree/3d45728415d2603dbceef5f6952817157f62d216) and [2025](https://github.com/gcorso/DiffDock/tree/85c49b60d3e0b0182a59ee43a34a6d7036981284) source versions.
- **Torsional Diffusion** contributed the conformer matching routines adapted through DiffDock. See the [MIT notice](LICENSES/Torsional-Diffusion.MIT.txt) and [source](https://github.com/gcorso/torsional-diffusion/tree/5f713b42d7000307655f272471014c6127ea59be).
- **PyTorch3D v0.7.0** supplies three rotation conversion functions. See the [BSD notice](LICENSES/PyTorch3D.BSD.txt) and [source](https://github.com/facebookresearch/pytorch3d/blob/276c9a8acbfa715f5802f26ec9f4141bde26ecb4/pytorch3d/transforms/rotation_conversions.py).

## Research credits

The conformational flow model builds on [ForceFM](https://papers.nips.cc/paper_files/paper/2025/hash/b3ee701cea4872c41356f32592a72289-Abstract-Conference.html) by Huanlei Guo, Song Liu and Bingyi Jing. Their [implementation](https://github.com/Guhuary/ForceFM/tree/172e565290c1d3214979c4d73347496de701b53a) served as the research baseline. The MIT license for FlowGuidedSampling does not cover the upstream ForceFM repository.

For the geometric formulation of flow matching, see Ricky T. Q. Chen and Yaron Lipman, [Flow Matching on General Geometries](https://arxiv.org/abs/2302.03660).

## External dependencies and data

[e3nn](https://github.com/e3nn/e3nn) provides irreducible representations and tensor products. Its [MIT notice](LICENSES/e3nn.MIT.txt) is included for reference. Python installs e3nn, PyTorch, PyTorch Geometric, SciPy, RDKit and other dependencies separately under their respective licenses.

The Python package contains no model checkpoints, ESM weights or molecular datasets. The study used [HiQBind](https://doi.org/10.6084/m9.figshare.27430305) and ESM-2 residue features. See the [study settings](https://github.com/nyelidl/FlowGuidedSampling/blob/main/packages/fm-guidance/docs/reproducibility.md) for details.
