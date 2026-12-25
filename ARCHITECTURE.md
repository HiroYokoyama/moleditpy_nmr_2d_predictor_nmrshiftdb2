# Architecture

| Module | Role |
| --- | --- |
| `database.py` | Reference shifts: rooted-fragment keys looked up in the bundled indexes |
| `correlation.py` | Geometry, equivalence of nuclei and the four experiments |
| `coupling.py` | H-H couplings and 1J(CH) |
| `dialog.py` | Result window, spectrum and 3D highlight |
| `__init__.py` | Metadata, menu entry, conditions dialog and worker thread |

**Copied code.** `database.py`, `coupling.py` and `scripts/build_reference.py` come
from `moleditpy_nmr_predicator_nmrshiftdb2` (commit 5460a47). `coupling.py` is a
shared module and must stay identical to the copies in that plugin and in
`moleditpy_nmr_predictor_cascade`.

**Shifts.** A key is the neighbourhood of a carbon within 4, 3 or 2 bonds, with its
stereochemistry. The exact stereostructure is tried first, then the widest
neighbourhood with three independent molecules, both in the chosen solvent. If none
matches, `reference_pooled.json.gz` is searched. It pools all solvents, including
spectra that name none, and also holds keys without stereochemistry, because many
records give no configuration.

**Conformers.** RDKit does not record which proton of a CH2 is which, so two
embeddings can exchange them, and averaging over conformers would mix axial with
equatorial. `conformers()` embeds once, labels every atom with its own isotope to
turn each centre into a stereo element, and embeds the ensemble with those fixed.

**Equivalence.** `equivalence_classes()` applies the substitution test: two nuclei
are equivalent if labelling either gives the same compound or its mirror image.

**Peaks.** Correlations are found first and shifts attached afterwards, so a missing
reference never hides a correlation. For equivalent nuclei the strongest pair counts.
