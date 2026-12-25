# NMR 2D Predictor for MoleditPy

Predicts the **correlation peaks** of HSQC, HMBC, COSY and NOESY spectra from the
3D structure, and places them at chemical shifts from **nmrshiftdb2** experimental
data. Everything runs offline.

## Use

Requires **MoleditPy >=5.0.0, <6.0.0**. Choose **Analysis → 2D NMR Prediction
(nmrshiftdb2)...**, a reference solvent and a geometry. The result window shows one
experiment at a time as a spectrum and a table. Selecting a peak marks both nuclei
in the 3D view. **Export CSV** writes all four experiments.

| Experiment | A peak means | Taken from |
| --- | --- | --- |
| HSQC | H bound to C; CH2 is negative (red) | bonds |
| HMBC | H and C two or three bonds apart | bonds, and the H-C-X-C dihedral for 3J |
| COSY | H and H with a resolved J, allylic 4J included | bonds, and the Karplus curve in rings |
| NOESY | H and H within 5 Å | distance, averaged as r^-6 |

## Stereochemistry

- E/Z and tetrahedral configurations decide the dihedral angles and distances, so
  isomers give different J values and NOEs.
- Diastereotopic protons (CH2 beside a stereocentre, axial/equatorial, =CH2) are
  separate rows. **The database has one shift per carbon**, so the two protons of a
  CH2 share a position although their couplings and NOEs differ.
- **Current 3D structure** uses the conformation as drawn. **Conformer ensemble**
  generates conformers and weights them by gas-phase force-field energy; use it for
  flexible molecules.
- Undefined stereocentres get one arbitrary configuration in the ensemble, and the
  result says so.

## Limits

- J values are typical textbook values and Karplus curves, not calculations.
  Strong/medium/weak follows J or the distance, not a simulated intensity.
- The sign of the NOE is not modelled. It is near zero for some medium-sized
  molecules (roughly 1000 g/mol), where ROESY is needed.
- Four-bond HMBC peaks, one-bond HMBC artefacts and exchangeable protons (OH, NH,
  SH) are left out.
- Shifts come from the chosen solvent. Where it has no reference, all solvents are
  used and the peak is dashed. Correlations without any reference shift are listed
  in the table with an empty position.
- Charged molecules, radicals and elements other than H, C, N, O, F, Si, P, S, Cl,
  Br and I are rejected.

[Validation](docs/VALIDATION.md) gives the shift errors and what was, and was not,
checked for the correlations.

## Licenses

Contains information from [nmrshiftdb2](https://nmrshiftdb.nmr.uni-koeln.de/), made
available under the **nmrshiftdb2 Database License**. The plugin software is
**GPL-3.0-only**. See [LICENSING.md](LICENSING.md).
