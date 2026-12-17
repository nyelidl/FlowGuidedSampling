# Develop PaCS-Q 2.0.0

The three sampling commands in `pacsq.cli` load the configuration through `config.configure` and call `runner.run`. Each cycle begins with a validated `State`. The engine yields frames, a selection module scores them and the runner saves the selected trajectory segment and restart state.

## Add a selection method

Subclass `SelectionModule` in `selection.py` and register it with `@register`. For a separate extension, import the module before invoking the CLI from Python.

1. Declare the description, units, supported objectives and compatible engines. Define each parameter with `Field`. The CLI uses these definitions for `info`, `init` and `check`. Mark rarely used parameters `advanced` to omit them from the default template.
2. Implement `evaluate` to return one scalar per frame. Score the full system before removing solvent from the stored trajectory. The ranking function handles minimization, maximization and target values.
3. For a stateful method, implement `begin_candidate`, `checkpoint`, `commit` and `restore`. Keep each candidate’s state separate until selection.

Use Å for positions and box vectors, and Å/ps for velocities. Each row of the box matrix is a lattice vector. Use `periodic.cell`, `minimum_image` and `cutoff_pairs` for periodic geometry. For skewed cells, rounding each fractional coordinate separately can select the wrong image. `PeriodicGroup` reconstructs bonded fragments before computing a group center.

## Add an MD engine

Register the adapter with `@engine` in `engines.py`. Declare the configuration fields, subsections, supported methods and dependencies. Implement `initial` and `candidate(parent, seed, scratch, cycle)`.

The candidate generator yields complete states in time order, with positions, velocities and box information for each frame. Record the number of integration steps, stride and time step on the adapter. Leave frame selection to the runner.

## Work with FM-Guidance

`fm_prepare.py` builds the atom map and receptor structure from the selected chains. `GuidanceModel.prepare_system` prepares the molecular features. PaCS-Q caches the resulting `PreparedSystem` and the input hashes.

Version the cache whenever its format changes. The cache depends on the topology, starting state, SDF, atom selections, embeddings, feature adapter and FM-Guidance version. Only load serialized objects from trusted sources.

Load the checkpoint once per run. At each cycle, pass the current starting coordinates to `predict` and align candidate displacements to that structure. When checking rankings, test both prepared graphs and automatically generated graphs. Ligand stereochemistry features can differ between the two.

## Save and resume a cycle

Hold the run lock while writing the full restart state, selected segment and scores to a temporary directory. Read back the state, check it, write the hashes and rename the directory atomically. Rebuild `progress.dat` from completed cycles.

On resume, verify the input and restart hashes. Repeat an interrupted cycle with the same seeds. Keep solvent removal confined to stored trajectories so a restart always has the full system. Parse legacy trajectory records as data and never execute their shell commands.

## Run tests and update the manuals

From `packages/pacs-q` in a development environment, run the test suite.

```sh
python -m pytest -q
```

Set `PACSQ_TEST_AMBER` or `PACSQ_TEST_QMMM` to include the corresponding native engine tests. Use `tests/benchmark_periodic.py` to measure the cost of exact image selection.

After step 1 of the [5TI7 walkthrough](../../../docs/5ti7.md), compare the field PaCS-Q predicts from the full system with the saved FM-Guidance prediction. The test also ranks three small displacements along and against the field without running MD.

```sh
FGS_5TI7=../../runs/5ti7 python -m pytest -q tests/test_5ti7.py
```

Edit [manual_text.json](manual_text.json) for translated text and [manual_source.py](manual_source.py) for shared commands and layout. Update the YAML examples in [examples](../examples/) and parameter definitions in the corresponding modules. Regenerate and check all four manuals together.

```sh
python docs/manual_source.py
PYTHONPATH=src python tests/check_manuals.py
```

The manuals and wheel read the version from `pacsq.__version__`. Keep [CITATION.cff](../CITATION.cff) in sync when releasing a new version.
