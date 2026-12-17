# Third-party notices

## PaCS-Q

The [MIT license](LICENSE) covers the original FlowGuidedSampling contributions to PaCS-Q and preserves the [upstream copyright notice](https://github.com/nyelidl/PaCS-Q/blob/main/LICENSE) for The Python Packaging Authority. The three native input templates come from `pacsq_toolkit/qmmm_setting.py` in PaCS-Q 1.2.6.

Lian Duan and collaborators developed the [PaCS-Q method](https://doi.org/10.1021/acs.jctc.5c00169) and the [Python toolkit](https://doi.org/10.1021/acs.jcim.5c00936). The demonstration inputs use a six-atom system created for this package.

## External dependencies

Python installs NumPy, SciPy, MDAnalysis, ParmEd, PyYAML, netCDF4 and OpenMM separately under their respective licenses. If you use AMBER, AmberTools or an external QM engine, obtain that software separately under its own terms.

FM-PaCS-MD calls FM-Guidance for model inference. See the [FM-Guidance notices](https://github.com/nyelidl/FlowGuidedSampling/blob/main/packages/fm-guidance/THIRD_PARTY_NOTICES.md) for ForceFM attribution and the licenses of included components. The PaCS-Q wheel contains no FM-Guidance code, model weights or benchmark trajectories.
