# Validation

## Shifts

Whole molecules (all spectra and stereoisomers of one connectivity) are held out,
one in five. Errors refer to the sites that have a reference.

| Index | 1H coverage | 1H MAE / ppm | 13C coverage | 13C MAE / ppm |
| --- | ---: | ---: | ---: | ---: |
| CDCl3 only | 49.6% | 0.130 | 45.5% | 1.675 |
| All solvents (fallback) | 72.4% | 0.163 | 68.7% | 1.812 |

The other solvents and the filter counts are in `provenance.json` and
`provenance_pooled.json` in `nmr_2d_predictor_nmrshiftdb2/data/`.

## Correlations

**The correlations have not been compared with measured 2D spectra.** nmrshiftdb2
lists about 100 each of COSY, HMBC and HSQC, but the SDF export has no peaks for them.

The tests check instead:

- the complete HSQC, HMBC and COSY peak lists of ethyl (E)-crotonate;
- NOE distances that tell E from Z, and J values that tell cis- from
  trans-4-tert-butylcyclohexyl chloride;
- which protons are equivalent, enantiotopic or diastereotopic, on eight structures;
- the r^-6 average of a methyl group against a direct calculation;
- that every conformer keeps the configuration.
