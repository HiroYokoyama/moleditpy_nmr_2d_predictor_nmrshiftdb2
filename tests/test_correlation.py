"""Correlations checked against structures whose 2D spectra are textbook knowledge."""

import math

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from nmr_2d_predictor_nmrshiftdb2 import correlation as c2d
from nmr_2d_predictor_nmrshiftdb2 import database as db


def embedded(smiles, seed=7):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    AllChem.MMFFOptimizeMolecule(mol)
    return mol


def pairs(result, name):
    """{(parent carbons of F2, F1 carbons or parents)}: peak, by heavy-atom index."""
    mol = result["mol_with_h"]

    def heavy(atoms):
        return tuple(sorted({
            i if mol.GetAtomWithIdx(i).GetAtomicNum() > 1
            else mol.GetAtomWithIdx(i).GetNeighbors()[0].GetIdx() for i in atoms}))

    return {(heavy(p["f2_atoms"]), heavy(p["f1_atoms"])): p for p in result["peaks"][name]}


@pytest.fixture(scope="module")
def crotonate():
    # C0 CH3, C1 OCH2, C3 C=O, C5 alpha, C6 beta, C7 CH3
    return c2d.predict(embedded("CCOC(=O)/C=C/C"))


def test_hsqc_has_one_peak_per_protonated_carbon_with_edited_sign(crotonate):
    found = pairs(crotonate, "HSQC")
    assert {f1[0]: p["sign"] for (_, f1), p in found.items()} == {0: 1, 1: -1, 5: 1, 6: 1, 7: 1}


def test_hmbc_reaches_two_and_three_bonds_only(crotonate):
    found = {(h[0], c[0]): p["path"] for (h, c), p in pairs(crotonate, "HMBC").items()}
    assert found == {
        (0, 1): "2J", (1, 0): "2J", (1, 3): "3J",
        (5, 3): "2J", (5, 6): "2J", (5, 7): "3J",
        (6, 3): "3J", (6, 5): "2J", (6, 7): "2J",
        (7, 5): "3J", (7, 6): "2J",
    }


def test_cosy_follows_the_spin_systems(crotonate):
    found = {tuple(sorted((a[0], b[0]))): p for (a, b), p in pairs(crotonate, "COSY").items()}
    assert set(found) == {(0, 1), (5, 6), (6, 7), (5, 7)}
    assert found[5, 6]["j"] == 17.0  # E
    assert found[5, 7]["path"] == "4J"
    assert found[5, 7]["strength"] == "weak"


def test_peaks_sit_at_the_reference_shifts(crotonate):
    peak = pairs(crotonate, "HSQC")[(7,), (7,)]
    assert peak["f2_ppm"] == pytest.approx(1.86, abs=0.1)
    assert peak["f1_ppm"] == pytest.approx(17.9, abs=1.0)


@pytest.mark.parametrize("smiles, close", [("C/C=C/C", False), ("C/C=C\\C", True)])
def test_noesy_tells_e_from_z(smiles, close):
    """The CH3-CH3 distance; both methyls are equivalent, so label one."""
    result = c2d.predict(embedded(smiles.replace("C", "CC", 1)))
    peak = pairs(result, "NOESY").get(((1,), (4,)))
    assert (peak is not None and peak["distance"] < 3.6) is close


def test_ring_couplings_tell_cis_from_trans():
    """tBu locks the ring, so H-C-Cl is axial (trans, large J) or equatorial (cis)."""
    largest = {}
    for smiles in ("CC(C)(C)[C@H]1CC[C@@H](Cl)CC1", "CC(C)(C)[C@H]1CC[C@H](Cl)CC1"):
        result = c2d.predict(Chem.MolFromSmiles(smiles), geometry=c2d.GEOMETRY_ENSEMBLE)
        mol = result["mol_with_h"]
        h = next(h for h in c2d.carbon_protons(mol)
                 if any(n.GetSymbol() == "Cl" for n in
                        mol.GetAtomWithIdx(h).GetNeighbors()[0].GetNeighbors()))
        largest[smiles] = max(p["j"] for p in result["peaks"]["COSY"]
                              if h in p["f2_atoms"] + p["f1_atoms"])
    low, high = sorted(largest.values())
    assert low < 5 and high > 8


def classes(smiles):
    mol = embedded(smiles)
    found = c2d.equivalence_classes(mol, c2d.carbon_protons(mol), {})
    return sorted(len(group) for group in set(found.values()))


@pytest.mark.parametrize("smiles, sizes", [
    ("CCO", [2, 3]),                    # enantiotopic CH2 protons are equivalent
    ("C[C@H](F)CC", [1, 1, 1, 3, 3]),   # diastereotopic beside a stereocentre
    ("C=CC", [1, 1, 1, 3]),             # cis and trans =CH2 protons
    ("C=C", [4]),
    ("C1CCCCC1", [12]),
    ("Cc1ccc(Cl)cc1", [2, 2, 3]),
    ("CC(C)O", [1, 6]),
    ("C[C@H](F)[C@@H](F)C", [2, 6]),    # meso
])
def test_equivalence_is_the_substitution_test(smiles, sizes):
    assert classes(smiles) == sizes


def test_methyl_noe_distance_is_the_r6_average():
    mol = embedded("CC=O")
    result = c2d.predict(mol)
    peak = result["peaks"]["NOESY"][0]
    xyz = mol.GetConformer().GetPositions()
    aldehyde = next(a.GetIdx() for a in mol.GetAtoms()
                    if a.GetSymbol() == "H" and a.GetNeighbors()[0].GetIdx() == 1)
    methyl = [a.GetIdx() for a in mol.GetAtomWithIdx(0).GetNeighbors() if a.GetSymbol() == "H"]
    inverse = sum(math.dist(xyz[aldehyde], xyz[h]) ** -6 for h in methyl) / 3
    assert peak["distance"] == pytest.approx(inverse ** (-1 / 6), abs=0.006)


def test_ensemble_keeps_the_configuration_and_warns_about_open_centres():
    fixed = c2d.predict(Chem.MolFromSmiles("C[C@H](F)CC"), geometry=c2d.GEOMETRY_ENSEMBLE)
    assert not any("unspecified" in note for note in fixed["notes"])
    model, weights, _, _ = c2d.conformers(fixed["mol_with_h"], c2d.GEOMETRY_ENSEMBLE)
    assert sum(weights.values()) == pytest.approx(1)
    for conformer in weights:
        probe = Chem.Mol(model)
        Chem.AssignStereochemistryFrom3D(probe, conformer)
        assert Chem.MolToSmiles(Chem.RemoveHs(probe)) == Chem.CanonSmiles("C[C@H](F)CC")
    opened = c2d.predict(Chem.MolFromSmiles("CC(F)CC"), geometry=c2d.GEOMETRY_ENSEMBLE)
    assert any("unspecified" in note for note in opened["notes"])


def test_flat_input_falls_back_to_the_ensemble():
    result = c2d.predict(Chem.MolFromSmiles("CCO"))
    assert result["geometry"] == c2d.GEOMETRY_ENSEMBLE
    assert any("No 3D structure" in note for note in result["notes"])
    assert any("Exchangeable" in note for note in result["notes"])


def test_correlations_survive_without_any_reference_shift(monkeypatch):
    original = db.predict

    def without(*args, **kwargs):
        result = original(*args, **kwargs)
        return dict(result, data=[])

    monkeypatch.setattr(db, "predict", without)
    result = c2d.predict(embedded("CCOC(=O)/C=C/C"))
    assert len(result["peaks"]["HMBC"]) == 11
    assert all(p["f2_ppm"] is None and p["f1_ppm"] is None for p in result["peaks"]["HMBC"])


def test_input_molecule_is_untouched():
    mol = embedded("C[C@H](Cl)CC")
    before = mol.ToBinary()
    c2d.predict(mol, geometry=c2d.GEOMETRY_ENSEMBLE)
    assert mol.ToBinary() == before


def test_cancellation_stops_the_prediction():
    with pytest.raises(db.PredictionCancelled):
        c2d.predict(embedded("CCO"), cancelled=lambda: True)


def test_pooled_shifts_are_marked_and_never_replace_solvent_references():
    mol = embedded("CC(C)CCCl")
    strict = {r["idx"]: r["ppm"] for r in db.predict(mol, "13C", allow_empty=True)["data"]}
    pooled = {r["idx"]: r for r in db.predict(mol, "13C", pooled=True)["data"]}
    for index, row in pooled.items():
        assert (row["method"] == "pooled_environment") is (index not in strict)
        if index in strict:
            assert row["ppm"] == strict[index]
