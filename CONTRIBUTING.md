# Contributing

## Report a problem

Include the steps to reproduce, expected and actual behavior, traceback (if
available), OS, Python, MoleditPy and plugin versions. For reference-search
issues, include a shareable structure or SMILES, nucleus and selected solvent.

## Development setup

```sh
python -m pip install pytest rdkit numpy matplotlib PySide6-Essentials
python -m pytest -q
```

The tests run real Qt and Matplotlib offscreen; only PyVista is replaced. Keep
`python_molecular_editor` beside this checkout to include the checks against the
real plugin API.

To rebuild the reference indexes see
[THIRD_PARTY_SOURCES.md](nmr_2d_predictor_nmrshiftdb2/THIRD_PARTY_SOURCES.md).

## Packaging

```sh
python scripts/release_common.py verify --version <PLUGIN_VERSION>
python scripts/release_common.py package --version <PLUGIN_VERSION>
```

## Pull requests

Use a branch and describe the resulting behavior and verification. Add tests
for changed prediction or interaction behavior, and manually verify GUI
changes. Keep internal exceptions visible to callers; UI callbacks should log
tracebacks and show an actionable message. Avoid empty exception handlers.

Contributions to plugin software use GPL-3.0-only. Source and derived reference
data retain the separate database license; see [LICENSING.md](LICENSING.md).
