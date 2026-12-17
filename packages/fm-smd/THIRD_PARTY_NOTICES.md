# Third-party notices

The [MIT license](LICENSE) covers the original FM-SMD code in FlowGuidedSampling, including the co-moving projection and the integrator built with OpenMM.

FM-SMD calls FM-Guidance for model inference. The [FM-Guidance notices](https://github.com/nyelidl/FlowGuidedSampling/blob/main/packages/fm-guidance/THIRD_PARTY_NOTICES.md) credit ForceFM and list the licenses for the model components.

## External dependencies

Python installs the following libraries separately under their respective licenses.

- [OpenMM](https://github.com/openmm/openmm) provides the simulation engine. The API, Reference and CPU components use the MIT license. Accelerator plugins have separate LGPL terms. See the [OpenMM component licenses](https://docs.openmm.org/latest/userguide/license.html).
- [NumPy](https://github.com/numpy/numpy) supplies array operations.
- [RDKit](https://github.com/rdkit/rdkit/blob/master/license.txt) handles molecular structures under the BSD-3-Clause license.
- [PyYAML](https://github.com/yaml/pyyaml/blob/main/LICENSE) reads configuration files under the MIT license.

The FM-SMD wheel contains no model weights, force-field files or molecular datasets.
