"""Stereochemical identity, solvent isolation, and visible reference evidence."""

import gzip
import json

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from nmr_2d_predictor_nmrshiftdb2 import database as db
from test_database import builder


def keys(smiles, center=0):
    mol, _ = db.heavy_graph(db.prepare_molecule(Chem.MolFromSmiles(smiles)))
    return db.environment_keys(mol, center)


@pytest.mark.parametrize("radius", [0, 2, 3, 4])
def test_e_z_and_unspecified_bonds_do_not_collapse(radius):
    assert len({keys(s)[radius] for s in ["C/C=C/C", "C/C=C\\C", "CC=CC"]}) == 3


@pytest.mark.parametrize("radius", [0, 2, 3, 4])
def test_enantiomers_share_achiral_solvent_reference(radius):
    assert keys("C[C@H](F)[C@H](Cl)O")[radius] == keys("C[C@@H](F)[C@@H](Cl)O")[radius]


@pytest.mark.parametrize("radius", [0, 2, 3, 4])
def test_diastereomers_and_unspecified_centers_are_distinct(radius):
    assert len({keys(s)[radius] for s in [
        "C[C@H](F)[C@H](Cl)O", "C[C@H](F)[C@@H](Cl)O", "CC(F)C(Cl)O"
    ]}) == 3


@pytest.mark.parametrize("smiles", ["C/C=C/C", "C[C@H](F)[C@H](Cl)O", "C[C@H]1CCC[C@H]1C"])
def test_stereo_keys_survive_atom_renumbering(smiles):
    mol, _ = db.heavy_graph(db.prepare_molecule(Chem.MolFromSmiles(smiles)))
    order = list(reversed(range(mol.GetNumAtoms())))
    other = Chem.RenumberAtoms(mol, order)
    for new, old in enumerate(order):
        assert db.environment_keys(other, new) == db.environment_keys(mol, old)


def _embedded(smiles, seed=1):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    return mol


def _is_cis(mol, idx, near, far, reference):
    return abs(rdMolTransforms.GetDihedralDeg(mol.GetConformer(), idx, near, far, reference)) < 90


@pytest.mark.parametrize("radius", [0, 2, 3, 4])
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_methyls_cis_and_trans_on_a_double_bond_have_their_own_keys(radius, seed):
    reference = _embedded("CC(C)=CC", 7)
    other = _embedded("CC=C(C)C", seed)
    sides = {_is_cis(reference, i, 1, 3, 4): _coordinate_keys(reference, i)[radius] for i in (0, 2)}
    assert len(set(sides.values())) == 2
    for idx in (3, 4):
        assert _coordinate_keys(other, idx)[radius] == sides[_is_cis(other, idx, 2, 1, 0)]


def _coordinate_keys(mol, center):
    heavy, mapping = db.heavy_graph(db.prepare_molecule(mol))
    return db.environment_keys(heavy, mapping[center])


@pytest.mark.parametrize("smiles, pair", [("CC(C)=C(C)C", (0, 2)), ("C=C(C)C", (2, 3)),
                                          ("CC(C)=CC(=O)C=C(C)C", None)])
def test_groups_that_symmetry_makes_equal_share_a_key(smiles, pair):
    mol = _embedded(smiles)
    if pair is None:  # phorone: the cis methyls of both ends
        pair = [next(i for i in methyls if _is_cis(mol, i, near, far, 4))
                for methyls, near, far in [((0, 2), 1, 3), ((8, 9), 7, 6)]]
    assert _coordinate_keys(mol, pair[0]) == _coordinate_keys(mol, pair[1])


def test_side_marks_stay_out_of_fragments_without_the_double_bond():
    """The OCH2 of an alkylidene malonate is an ordinary ethyl ester at radius 2."""
    malonate = _embedded("CCOC(=O)C(=CC)C(=O)OCC")
    assert _coordinate_keys(malonate, 1)[2] == keys("CCOC(=O)CC", 1)[2]
    assert _coordinate_keys(malonate, 3)[3] != _coordinate_keys(malonate, 8)[3]


def test_atoms_at_one_place_do_not_stop_the_search():
    mol = Chem.MolFromSmiles("CC(C)=CC")
    mol.AddConformer(Chem.Conformer(mol.GetNumAtoms()))
    assert db.heavy_graph(mol)[0].GetNumAtoms() == 5


def test_bundled_references_tell_prenyl_methyls_apart():
    mol = _embedded("CC(C)=CC")
    ppm = {row["idx"]: row["ppm"] for row in db.predict(mol, "13C")["data"]}
    for idx in (0, 2):
        assert ppm[idx] == pytest.approx(17.7 if _is_cis(mol, idx, 1, 3, 4) else 25.7, abs=0.4)


@pytest.mark.parametrize("smiles, pair, near, far, reference, cis, trans", [
    ("CN(C)C=O", (0, 2), 1, 3, 4, 31.0, 36.1),
    ("CC(=O)N(C)C", (4, 5), 3, 1, 2, 34.8, 37.9),
    ("O=CN1CCCCC1", (3, 7), 2, 1, 0, 40.4, 46.6),
    ("CC(C)=NOC(=O)Nc1ccccc1", (0, 2), 1, 3, 4, 16.8, 21.8),
])
@pytest.mark.parametrize("seed", [1, 2])
def test_sides_of_amides_and_imines_have_their_own_shifts(smiles, pair, near, far, reference, cis, trans, seed):
    mol = _embedded(smiles, seed)
    ppm = {row["idx"]: row["ppm"] for row in db.predict(mol, "13C")["data"]}
    for idx in pair:
        expected = cis if _is_cis(mol, idx, near, far, reference) else trans
        assert ppm[idx] == pytest.approx(expected, abs=0.05)


@pytest.mark.parametrize("smiles, pair", [
    ("CN(C)C(=O)OC", (0, 2)), ("CN(C)C(=O)N(C)C", (0, 2)), ("CN(C)C(=O)Cl", (0, 2)),
    ("O=C(C)n1cccc1", (4, 7)), ("CN(C)S(=O)(=O)C", (0, 2)), ("CC(C)=N", (0, 2)), ("CN(C)CC", (0, 2)),
])
def test_groups_that_turn_fast_share_a_key(smiles, pair):
    mol = _embedded(smiles)
    assert _coordinate_keys(mol, pair[0]) == _coordinate_keys(mol, pair[1])


def test_one_side_with_too_few_references_uses_both_sides():
    codes = _coordinate_keys(_embedded("CC(=O)N(CC)CC"), 4)
    assert set(codes) == {0, 4, 3, 2, -4, -3, -2}
    index = {db.index_key("13C", 2, codes[-2]): [41.0, 40.0, 43.0, 3]}
    assert db.find_reference(index, "13C", codes)["ppm"] == 41.0
    index[db.index_key("13C", 2, codes[2])] = [40.0, 40.0, 40.2, 3]
    found = db.find_reference(index, "13C", codes)
    assert (found["ppm"], found["radius"]) == (40.0, 2)
    index[db.index_key("13C", 2, codes[2])] = [40.0, 40.0, 40.2, 2]
    assert db.find_reference(index, "13C", codes)["ppm"] == 41.0


def test_reversed_amide_assignment_is_turned_round():
    """Records name the two methyls either way; the one cis to O has the lower shift."""
    mol = _embedded("CN(C)C=O")
    heavy, _ = db.heavy_graph(db.prepare_molecule(mol))
    cis, trans = (0, 2) if _is_cis(mol, 0, 1, 3, 4) else (2, 0)
    assert builder.reversed_sides(heavy, {cis: 31.0, trans: 36.0}) == ()
    assert builder.reversed_sides(heavy, {cis: 36.0}) == ()
    assert builder.reversed_sides(heavy, {cis: 36.0, trans: 31.0}) == ((cis, trans),)
    turned = builder.exchange_sides(heavy, ((cis, trans),))
    assert db.environment_keys(turned, cis) == db.environment_keys(heavy, trans)
    assert db.environment_keys(turned, trans) == db.environment_keys(heavy, cis)
    prenyl, _ = db.heavy_graph(db.prepare_molecule(_embedded("CC(C)=CC")))
    assert builder.reversed_sides(prenyl, {0: 17.0, 2: 25.0}) == builder.reversed_sides(prenyl, {0: 25.0, 2: 17.0}) == ()


def test_explicit_hydrogens_do_not_change_stereostructure():
    mol = Chem.MolFromSmiles("C[C@H](F)[C@H](Cl)O")
    a, _ = db.heavy_graph(mol)
    b, _ = db.heavy_graph(Chem.AddHs(mol))
    assert db.environment_keys(a, 0) == db.environment_keys(b, 0)


def test_axial_stereo_is_rejected_instead_of_silently_pooled():
    mol = Chem.MolFromSmiles("c1ccccc1-c1ccccc1")
    single = next(b for b in mol.GetBonds() if b.GetBondType() == Chem.BondType.SINGLE)
    single.SetStereo(Chem.BondStereo.STEREOATROPCW)
    with pytest.raises(ValueError, match="Axial"):
        db.prepare_molecule(mol)


def test_stereochemistry_is_perceived_from_3d_without_mutating_host():
    mol = Chem.AddHs(Chem.MolFromSmiles("C[C@H](F)[C@H](Cl)O"))
    assert AllChem.EmbedMolecule(mol, randomSeed=751) == 0
    expected, _ = db.heavy_graph(db.prepare_molecule(mol))
    Chem.RemoveStereochemistry(mol)
    before = Chem.MolToMolBlock(mol)
    inferred, _ = db.heavy_graph(db.prepare_molecule(mol))
    assert db.environment_keys(inferred, 0) == db.environment_keys(expected, 0)
    assert Chem.MolToMolBlock(mol) == before


def write_index(path, entries, solvents):
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        json.dump({"encoder": db.ENCODER, "solvents": solvents, "entries": entries}, handle)


def test_solvent_filter_never_borrows_other_solvents(tmp_path):
    code = keys("CCO")[0]
    entries = {db.index_key("13C", 0, code, "CDCl3"): [15, 14, 16, 1],
               db.index_key("13C", 0, code, "DMSO-d6"): [20, 19, 21, 1]}
    path = tmp_path / "reference.gz"
    write_index(path, entries, ["CDCl3", "DMSO-d6", "D2O"])
    for solvent, ppm in [("CDCl3", 15), ("DMSO-d6", 20)]:
        result = db.predict(Chem.MolFromSmiles("CCO"), "13C", path, solvent=solvent)
        assert result["solvent"] == solvent
        assert result["data"][0]["ppm"] == ppm
        assert solvent in result["model_note"]
    with pytest.raises(ValueError, match="No supported sites"):
        db.predict(Chem.MolFromSmiles("CCO"), "13C", path, solvent="D2O")


def test_stereoisomers_return_their_own_observed_values(tmp_path):
    trans, cis = keys("C/C=C/C"), keys("C/C=C\\C")
    entries = {db.index_key("13C", 0, trans[0]): [16.8, 16, 17, 1],
               db.index_key("13C", 0, cis[0]): [11.4, 11, 12, 1]}
    path = tmp_path / "reference.gz"
    write_index(path, entries, ["CDCl3"])
    for smiles, ppm in [("C/C=C/C", 16.8), ("C/C=C\\C", 11.4)]:
        result = db.predict(Chem.MolFromSmiles(smiles), "13C", path)
        assert result["data"][0]["ppm"] == ppm
    with pytest.raises(ValueError, match="No supported sites"):
        db.predict(Chem.MolFromSmiles("CC=CC"), "13C", path)


def test_source_aliases_are_explicit_and_mixed_solvents_are_excluded():
    reverse = {label: name for name, label in db.SOLVENTS.items()}
    assert reverse["Dimethylsulphoxide-D6 (DMSO-D6, C2D6SO)"] == "DMSO-d6"
    assert "DMSO" not in reverse
    assert "Chloroform-D1 (CDCl3) + Methanol-D4 (CD3OD)" not in reverse


def test_repeated_measurements_contribute_range_without_inflating_support():
    codes = keys("CCO")
    entries = builder.aggregate([("one", "CDCl3", "13C", codes, 15, 12, 18)])
    assert entries[db.index_key("13C", 0, codes[0])] == [15, 12, 18, 1]
    assert db.index_key("13C", 2, codes[2]) not in entries


def test_exact_matches_skip_local_fragment_work(tmp_path, monkeypatch):
    entries = {db.index_key("13C", 0, keys("CCO")[0]): [15, 12, 18, 1]}
    # Include both C sites so no unmatched site needs local fragments.
    entries[db.index_key("13C", 0, keys("CCO", 1)[0])] = [55, 54, 56, 1]
    path = tmp_path / "reference.gz"
    write_index(path, entries, ["CDCl3"])
    monkeypatch.setattr(db, "environment_keys", lambda *a, **kw: pytest.fail("Unneeded local fragment generation"))
    assert len(db.predict(Chem.MolFromSmiles("CCO"), "13C", path)["data"]) == 2
