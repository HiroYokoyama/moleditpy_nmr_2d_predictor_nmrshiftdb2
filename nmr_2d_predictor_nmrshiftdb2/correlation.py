"""Stereo-aware 2D NMR correlations: HSQC, HMBC, COSY and NOESY.

Which nuclei correlate follows from the structure, not from the database:

* HSQC   one-bond C-H pairs, with the sign of a multiplicity-edited spectrum
* HMBC   C-H pairs two and three bonds apart, 3J from the H-C-X-C dihedral
* COSY   H-H pairs with a resolved J (coupling.py, plus allylic 4J)
* NOESY  H-H pairs close in space, from <r^-6> over the conformers

Only the peak positions come from the nmrshiftdb2 reference shifts. A
correlation whose shift has no reference is kept with ``None`` as its ppm: it
is still expected in the spectrum, only its position is unknown.

Depends on RDKit only (no Qt), like database.py and coupling.py.
"""

from collections import defaultdict
import math

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign, rdMolTransforms

from . import coupling, database

EXPERIMENTS = ("HSQC", "HMBC", "COSY", "NOESY")

GEOMETRY_CURRENT = "Current 3D structure"
GEOMETRY_ENSEMBLE = "Conformer ensemble"
GEOMETRIES = (GEOMETRY_CURRENT, GEOMETRY_ENSEMBLE)

#: H-H distances (Angstrom): upper limits of a strong / medium / weak NOE.
NOE_STRONG, NOE_MEDIUM, NOE_MAX = 2.7, 3.5, 5.0

#: J (Hz) from which a COSY or HMBC peak counts as strong / medium.
J_STRONG, J_MEDIUM = 5.0, 2.0

#: HMBC long-range delay, given as the coupling it is optimised for (Hz).
HMBC_OPTIMUM_J = 8.0

#: 3J(CH) = A + B cos(phi) + C cos(2 phi), Wasylishen & Schaefer (1973).
CH_KARPLUS = (4.26, -1.00, 3.56)

J_ALLYLIC = 1.5
BOLTZMANN_KCAL = 0.0019872 * 298.15


# ===========================================================================
# 1. Entry point
# ===========================================================================


def predict(mol, solvent=database.SOLVENT, geometry=GEOMETRY_CURRENT, index_path=None,
            cancelled=None):
    """Every expected correlation of ``mol``.

    Returns a dict with ``peaks`` ({experiment: [peak, ...]}), ``mol_with_h``,
    ``shifts`` ({atom index: reference row}), ``geometry`` and ``notes``. The
    indices of heavy atoms and explicit hydrogens are those of ``mol``.

    A peak holds ``f2_atoms``/``f1_atoms`` (tuples of equivalent atoms; F2 is
    always 1H), ``f2_ppm``/``f1_ppm`` (None without a reference), ``strength``
    (strong/medium/weak), ``intensity`` (0-1), ``sign``, ``diagonal``, ``pooled``
    (a shift is an all-solvent estimate), ``path`` ("1J", "3J", "NOE"...), and ``j`` (Hz) or ``distance`` (Angstrom).
    """
    if geometry not in GEOMETRIES:
        raise ValueError("Choose a supported geometry from the prediction dialog.")
    shifts = {}
    result = None
    for nucleus in ("1H", "13C"):
        result = database.predict(mol, nucleus, index_path, cancelled=cancelled,
                                  solvent=solvent, allow_empty=True, pooled=True)
        shifts.update({row["idx"]: row for row in result["data"]})
    mol_h = result["mol_with_h"]
    model, weights, used, notes = conformers(mol_h, geometry, cancelled)
    ppm = {i: row["ppm"] for i, row in shifts.items()}
    protons = equivalence_classes(model, carbon_protons(model), ppm, cancelled)
    carbons = equivalence_classes(
        model, [a.GetIdx() for a in model.GetAtoms() if a.GetAtomicNum() == 6], ppm, cancelled)
    database.check_cancelled(cancelled)
    peaks = {
        "HSQC": hsqc(model, protons, carbons),
        "HMBC": hmbc(model, weights, protons, carbons),
        "COSY": cosy(model, weights, protons),
        "NOESY": noesy(model, weights, protons),
    }
    for rows in peaks.values():
        for peak in rows:
            peak["f2_ppm"] = ppm.get(peak["f2_atoms"][0])
            peak["f1_ppm"] = ppm.get(peak["f1_atoms"][0])
            peak["pooled"] = any(
                shifts.get(peak[axis][0], {}).get("method") == "pooled_environment"
                for axis in ("f2_atoms", "f1_atoms"))
            homonuclear = peak["experiment"] in ("COSY", "NOESY")
            peak["diagonal"] = (homonuclear and peak["f2_ppm"] is not None
                                and peak["f1_ppm"] is not None
                                and abs(peak["f2_ppm"] - peak["f1_ppm"]) < 0.01)
        rows.sort(key=lambda p: (p["f2_atoms"], p["f1_atoms"]))
    if any(a.GetAtomicNum() == 1 and a.GetNeighbors()[0].GetAtomicNum() != 6
           for a in model.GetAtoms()):
        notes.append("Exchangeable protons (OH, NH, SH) are left out.")
    return {"peaks": peaks, "mol_with_h": mol_h, "shifts": shifts, "solvent": solvent,
            "geometry": used, "notes": notes, "attribution": database.ATTRIBUTION,
            "data_license_url": database.DATA_LICENSE_URL}


# ===========================================================================
# 2. Geometry
# ===========================================================================


def conformers(mol_h, geometry, cancelled=None):
    """``(mol, {conformer id: weight}, geometry used, notes)``.

    The ensemble keeps the configuration of ``mol_h``. Centres left unspecified
    are fixed to one arbitrary configuration, that of a first embedding;
    otherwise every conformer could be another stereoisomer. The same step fixes
    which proton of each CH2 is which. RDKit does not number them by position, so
    averaging would otherwise mix axial with equatorial protons.
    """
    notes = []
    if geometry == GEOMETRY_CURRENT:
        if coupling._has_3d(mol_h):
            model = Chem.Mol(mol_h, confId=mol_h.GetConformer().GetId())
            return model, {model.GetConformer().GetId(): 1.0}, geometry, notes
        notes.append("No 3D structure: a conformer ensemble was used.")

    model = Chem.Mol(mol_h)
    model.RemoveAllConformers()
    open_sites = [s for s in Chem.FindPotentialStereo(model)
                  if s.specified == Chem.StereoSpecified.Unspecified]
    params = AllChem.ETKDGv3()
    params.randomSeed = 0xC0FFEE
    if open_sites:
        notes.append(f"{len(open_sites)} stereo element(s) unspecified: one arbitrary "
                     "configuration was used. Define them for reliable NOEs.")
    if AllChem.EmbedMolecule(model, params) != 0:
        raise ValueError("No 3D structure could be generated for this molecule.")
    # With every atom labelled, each tetrahedral atom and double bond is a
    # stereo element, which the embedding then has to reproduce.
    isotopes = [a.GetIsotope() for a in model.GetAtoms()]
    for atom in model.GetAtoms():
        atom.SetIsotope(atom.GetIdx() + 1)
    Chem.AssignStereochemistryFrom3D(model)
    model.RemoveAllConformers()
    database.check_cancelled(cancelled)
    count = 50 if model.GetNumHeavyAtoms() <= 40 else 20
    params.pruneRmsThresh = 0.3
    ids = list(AllChem.EmbedMultipleConfs(model, count, params))
    for atom, isotope in zip(model.GetAtoms(), isotopes):
        atom.SetIsotope(isotope)
    if not ids:
        raise ValueError("No 3D structure could be generated for this molecule.")
    database.check_cancelled(cancelled)
    if AllChem.MMFFHasAllMoleculeParams(model):
        optimized = AllChem.MMFFOptimizeMoleculeConfs(model, numThreads=0, maxIters=2000)
    else:
        optimized = AllChem.UFFOptimizeMoleculeConfs(model, numThreads=0, maxIters=2000)
    database.check_cancelled(cancelled)
    energies = {i: energy for i, (_status, energy) in zip(ids, optimized)}
    weights = _boltzmann(_unique(model, energies))
    for i in ids:
        if i not in weights:
            model.RemoveConformer(i)
    notes.append(f"{len(weights)} conformer(s), Boltzmann-weighted by gas-phase force-field energy.")
    return model, weights, GEOMETRY_ENSEMBLE, notes


def _unique(model, energies):
    """Drop conformers that minimised to one already kept."""
    heavy = Chem.RemoveHs(model)
    kept = {}
    for i, energy in sorted(energies.items(), key=lambda item: item[1]):
        if not any(abs(energy - other) < 0.05
                   and rdMolAlign.AlignMol(heavy, heavy, prbCid=i, refCid=j) < 0.2
                   for j, other in kept.items()):
            kept[i] = energy
    return kept


def _boltzmann(energies):
    low = min(energies.values())
    raw = {i: math.exp(-(e - low) / BOLTZMANN_KCAL) for i, e in energies.items()}
    kept = {i: w for i, w in raw.items() if w >= 0.005}
    total = sum(kept.values())
    return {i: w / total for i, w in kept.items()}


# ===========================================================================
# 3. Which nuclei are equivalent
# ===========================================================================


def carbon_protons(mol):
    return [a.GetIdx() for a in mol.GetAtoms()
            if a.GetAtomicNum() == 1 and a.GetNeighbors()[0].GetAtomicNum() == 6]


def equivalence_classes(mol, atoms, ppm, cancelled=None):
    """``{atom: (equivalent atoms)}`` by the isotope substitution test.

    Two nuclei are equivalent if labelling one or the other gives the same
    compound or its mirror image. Diastereotopic protons (a CH2 beside a
    stereocentre, axial/equatorial, the two ends of =CH2) give different
    compounds and stay apart. Nuclei with different reference shifts, such as
    the two methyls of an amide, are never merged.
    """
    groups = defaultdict(list)
    conformer = mol.GetConformer().GetId()
    for index in atoms:
        database.check_cancelled(cancelled)
        labelled = Chem.Mol(mol)
        atom = labelled.GetAtomWithIdx(index)
        atom.SetIsotope(2 if atom.GetAtomicNum() == 1 else 14)
        Chem.AssignStereochemistryFrom3D(labelled, conformer, replaceExistingTags=True)
        labelled = Chem.RemoveHs(labelled)
        code = Chem.MolToSmiles(labelled)
        mirror = Chem.Mol(labelled)
        for center in mirror.GetAtoms():
            center.InvertChirality()
        groups[min(code, Chem.MolToSmiles(mirror)), ppm.get(index)].append(index)
    return {i: tuple(members) for members in groups.values() for i in members}


# ===========================================================================
# 4. The experiments
# ===========================================================================


def _peak(experiment, f2, f1, path, intensity, strength, **extra):
    return dict({"experiment": experiment, "f2_atoms": f2, "f1_atoms": f1, "path": path,
                 "intensity": intensity, "strength": strength, "sign": 1,
                 "j": None, "distance": None}, **extra)


def j_strength(j):
    return "strong" if j >= J_STRONG else "medium" if j >= J_MEDIUM else "weak"


def noe_strength(distance):
    return ("strong" if distance <= NOE_STRONG else
            "medium" if distance <= NOE_MEDIUM else "weak")


def hsqc(mol, protons, carbons):
    """One peak per CH, CH2 or CH3; CH2 is negative, as in an edited HSQC."""
    attached = defaultdict(set)
    for h in protons:
        attached[carbons[mol.GetAtomWithIdx(h).GetNeighbors()[0].GetIdx()]].add(h)
    peaks = []
    for c_class, members in attached.items():
        carbon = mol.GetAtomWithIdx(c_class[0])
        count = sum(n.GetIdx() in protons for n in carbon.GetNeighbors())
        peaks.append(_peak("HSQC", tuple(sorted(members)), c_class, "1J", 1.0, "strong",
                           j=coupling.one_bond_ch(carbon), sign=-1 if count == 2 else 1))
    return peaks


def hmbc(mol, weights, protons, carbons):
    """Two- and three-bond C-H correlations, the strongest path per pair."""
    best = {}
    for h in protons:
        first = mol.GetAtomWithIdx(h).GetNeighbors()[0]
        near = {n.GetIdx() for n in first.GetNeighbors()} | {first.GetIdx()}
        for second in first.GetNeighbors():
            if second.GetAtomicNum() == 1:
                continue
            found = []
            if second.GetAtomicNum() == 6:
                found.append((second.GetIdx(), two_bond_ch(first, second), "2J"))
            for third in second.GetNeighbors():
                if third.GetAtomicNum() == 6 and third.GetIdx() not in near:
                    found.append((third.GetIdx(),
                                  three_bond_ch(mol, weights, h, first, second, third), "3J"))
            for c, j, path in found:
                key = protons[h], carbons[c]
                if key not in best or j > best[key][0]:
                    best[key] = j, path
    return [_peak("HMBC", h, c, path,
                  math.sin(math.pi * min(j, HMBC_OPTIMUM_J) / (2 * HMBC_OPTIMUM_J)) ** 2,
                  j_strength(j), j=round(j, 1))
            for (h, c), (j, path) in best.items()]


def two_bond_ch(first, second):
    """Typical |2J(CH)| in Hz for H-first-second."""
    if coupling._is_carbonyl_carbon(first):
        return 25.0  # H-C(=O)-C
    kinds = coupling._hybridization(first), coupling._hybridization(second)
    if kinds == ("sp", "sp"):
        return 49.0  # H-C#C
    if first.GetIsAromatic() and second.GetIsAromatic():
        return 1.1
    if kinds == ("sp2", "sp2"):
        return 2.5
    return 4.5 if kinds == ("sp3", "sp3") else 6.0


def three_bond_ch(mol, weights, h, first, second, third):
    """3J(CH) in Hz; the angle counts only where the central bond cannot rotate."""
    base, one, two = CH_KARPLUS
    bond = mol.GetBondBetweenAtoms(first.GetIdx(), second.GetIdx())
    if not bond.IsInRing() and bond.GetBondTypeAsDouble() < 1.4:
        return base  # both cosine terms average to zero on free rotation
    total = 0.0
    for conformer, weight in weights.items():
        phi = rdMolTransforms.GetDihedralRad(
            mol.GetConformer(conformer), h, first.GetIdx(), second.GetIdx(), third.GetIdx())
        # A linear H-C#C-C path has no dihedral.
        value = (base + one * math.cos(phi) + two * math.cos(2 * phi)
                 if math.isfinite(phi) else base)
        total += weight * value
    return total


def cosy(mol, weights, protons):
    """H-H pairs with a resolved coupling, averaged over the conformers."""
    averaged, kinds = defaultdict(float), {}
    for conformer, weight in weights.items():
        single = Chem.Mol(mol, confId=conformer)
        for item in coupling.predict_hh_couplings(single, min_j=0.0):
            pair = item["h1"], item["h2"]
            averaged[pair] += weight * item["j"]
            kinds[pair] = item["kind"].split()[0]
    for pair in _allylic_pairs(mol, protons):
        if pair not in averaged:
            averaged[pair], kinds[pair] = J_ALLYLIC, "4J"
    best = {}
    for (a, b), j in averaged.items():
        if a not in protons or b not in protons or protons[a] == protons[b]:
            continue
        key = tuple(sorted((protons[a], protons[b])))
        if j >= coupling.MIN_RESOLVED_J and (key not in best or j > best[key][0]):
            best[key] = j, kinds[a, b]
    return [_peak("COSY", a, b, path, min(1.0, j / 10.0), j_strength(j), j=round(j, 1))
            for (a, b), (j, path) in best.items()]


def _allylic_pairs(mol, protons):
    """H-C(sp3)-C=C-H proton pairs."""
    query = Chem.MolFromSmarts("[#1][CX4][#6]=[#6][#1]")
    for match in mol.GetSubstructMatches(query, maxMatches=100000):
        if match[0] in protons and match[4] in protons:
            yield min(match[0], match[4]), max(match[0], match[4])


def noesy(mol, weights, protons):
    """H-H pairs whose <r^-6> averaged distance is at most NOE_MAX.

    Equivalent protons on one carbon (a methyl) are averaged. Symmetry-related
    groups overlap in the spectrum, so the closest pair of them counts.
    """
    units = defaultdict(list)
    for h, members in protons.items():
        units[members, mol.GetAtomWithIdx(h).GetNeighbors()[0].GetIdx()].append(h)
    units = sorted(units.items())
    points = [(mol.GetConformer(i).GetPositions(), w) for i, w in weights.items()]
    best = {}
    for n, ((class_a, _), atoms_a) in enumerate(units):
        for (class_b, _), atoms_b in units[n + 1:]:
            if class_a == class_b:
                continue
            total = 0.0
            for xyz, weight in points:
                inverse = sum(sum((xyz[a] - xyz[b]) ** 2) ** -3 for a in atoms_a for b in atoms_b)
                total += weight * inverse / (len(atoms_a) * len(atoms_b))
            distance = float(total) ** (-1 / 6)
            key = tuple(sorted((class_a, class_b)))
            if distance <= NOE_MAX and distance < best.get(key, math.inf):
                best[key] = distance
    return [_peak("NOESY", a, b, "NOE", min(1.0, (2.0 / d) ** 2), noe_strength(d),
                  distance=round(d, 2))
            for (a, b), d in best.items()]
