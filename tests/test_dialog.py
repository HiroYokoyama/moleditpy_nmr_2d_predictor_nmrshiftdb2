"""The result window and the worker, with real Qt widgets."""

import csv
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

import nmr_2d_predictor_nmrshiftdb2 as plugin
from nmr_2d_predictor_nmrshiftdb2 import correlation, database


@pytest.fixture
def shown(app):
    from nmr_2d_predictor_nmrshiftdb2.dialog import ResultDialog

    mol = Chem.AddHs(Chem.MolFromSmiles("CCOC(=O)/C=C/C"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    context = MagicMock()
    context.current_molecule = mol
    dialog = ResultDialog(None, correlation.predict(mol), context)
    yield dialog, context
    dialog.close()


@pytest.mark.parametrize("name", correlation.EXPERIMENTS)
def test_every_experiment_fills_table_and_spectrum(shown, name):
    dialog, _ = shown
    dialog.experiment.setCurrentText(name)
    assert dialog.table.rowCount() == len(dialog.result["peaks"][name]) > 0
    assert dialog._drawn
    dialog.canvas.draw()
    left, right = dialog.axes.get_xlim()
    bottom, top = dialog.axes.get_ylim()
    assert left > right and bottom > top  # ppm runs right to left and downwards


@pytest.mark.parametrize("name", correlation.EXPERIMENTS)
def test_projections_have_a_visible_baseline(shown, name):
    dialog, _ = shown
    dialog.experiment.setCurrentText(name)
    _, top, side = dialog.figure.axes
    assert list(top.lines[0].get_ydata()) == [0, 0]
    assert list(side.lines[0].get_xdata()) == [0, 0]
    assert min(top.get_ylim()) < 0 and min(side.get_xlim()) < 0


def test_filters_apply_to_table_and_spectrum(shown):
    dialog, _ = shown
    dialog.experiment.setCurrentText("NOESY")
    total = dialog.table.rowCount()
    dialog.cutoff.setValue(3.0)
    assert 0 < dialog.table.rowCount() < total
    assert all(p["distance"] <= 3.0 for p in dialog.peaks)
    dialog.experiment.setCurrentText("COSY")
    everything = dialog.table.rowCount()
    dialog.weak.setChecked(False)
    assert dialog.table.rowCount() == everything - 1  # the allylic 4J


def test_click_selects_the_row_and_marks_both_nuclei_in_3d(shown):
    dialog, context = shown
    dialog.experiment.setCurrentText("HMBC")
    dialog.canvas.draw()
    x, y, row = dialog._drawn[0]
    px, py = dialog.axes.transData.transform((x, y))
    dialog._on_click(SimpleNamespace(inaxes=dialog.axes, button=1, x=px, y=py))
    assert dialog.peaks[row] in dialog._selected
    names = [call.kwargs["name"] for call in context.plotter.add_mesh.call_args_list]
    assert {n.split("_")[1] for n in names} == {"f2", "f1", "line"}
    assert all(call.kwargs["reset_camera"] is False
               for call in context.plotter.add_mesh.call_args_list)
    labels = context.plotter.add_point_labels.call_args
    assert any("\n" in text for text in labels.args[1])
    drawn = set(dialog._actors)
    dialog.table.clearSelection()
    assert {call.args[0] for call in context.plotter.remove_actor.call_args_list} >= drawn
    assert dialog._actors == []


def test_highlight_is_larger_than_the_drawn_atom(shown):
    """The host draws atoms at 0.3 of the van der Waals radius."""
    import sys

    dialog, _ = shown
    sphere = sys.modules["pyvista"].Sphere
    sphere.reset_mock()
    dialog.experiment.setCurrentText("HSQC")
    dialog.table.selectRow(0)
    radii = {round(call.kwargs["radius"], 3) for call in sphere.call_args_list}
    table = Chem.GetPeriodicTable()
    assert radii == {round(table.GetRvdw(s) * 0.42, 3) for s in "HC"}
    assert min(radii) > table.GetRvdw("H") * 0.3 and max(radii) > table.GetRvdw("C") * 0.3


def test_replaced_structure_removes_the_highlight(shown):
    dialog, context = shown
    dialog.table.selectRow(0)
    assert dialog._actors
    context.current_molecule = Chem.MolFromSmiles("CCC")
    dialog._check_source()
    assert dialog._actors == [] and "changed" in dialog.status.text()
    dialog.table.selectRow(1)
    assert dialog._actors == []


def test_closing_stops_the_timer_and_removes_highlights(shown):
    dialog, _ = shown
    dialog.table.selectRow(0)
    dialog._shutdown()
    assert not dialog.timer.isActive() and dialog._actors == []


def test_unplaced_correlations_stay_in_the_table(app):
    from nmr_2d_predictor_nmrshiftdb2.dialog import ResultDialog

    mol = Chem.AddHs(Chem.MolFromSmiles("CCOC(=O)/C=C/C"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    result = correlation.predict(mol)
    result["shifts"] = {}
    for rows in result["peaks"].values():
        for peak in rows:
            peak.update(f2_ppm=None, f1_ppm=None, diagonal=False)
    context = MagicMock()
    context.current_molecule = mol
    dialog = ResultDialog(None, result, context)
    dialog.experiment.setCurrentText("HMBC")
    dialog.canvas.draw()
    assert dialog.table.rowCount() == 11 and not dialog._drawn
    assert "11 without a reference shift" in dialog.status.text()
    dialog.close()


def test_csv_holds_all_experiments_and_the_attribution(shown, tmp_path):
    dialog, _ = shown
    path = tmp_path / "peaks.csv"
    dialog.weak.setChecked(False)
    with patch("nmr_2d_predictor_nmrshiftdb2.dialog.QFileDialog.getSaveFileName",
               return_value=(str(path), "")):
        dialog.export_csv()
    with path.open(encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle))
    peaks = [r for r in rows if r and r[0] in correlation.EXPERIMENTS]
    assert len(peaks) == sum(map(len, dialog.result["peaks"].values()))
    assert ["# Attribution", database.ATTRIBUTION] in rows


def test_worker_reports_result_or_error():
    results, errors = [], []
    for smiles in ("CCO", "[Na+]"):
        worker = plugin.PredictorWorker(Chem.MolFromSmiles(smiles), "CDCl3",
                                        correlation.GEOMETRY_ENSEMBLE)
        worker.finished_signal.connect(results.append)
        worker.error_signal.connect(errors.append)
        worker.run()
    assert set(results[0]["peaks"]) == set(correlation.EXPERIMENTS)
    assert len(results) == len(errors) == 1


def test_menu_run_opens_one_result_window(app):
    """The whole path from the menu to the window, through the real thread."""
    from PySide6.QtCore import QElapsedTimer
    from PySide6.QtWidgets import QMainWindow

    window = QMainWindow()
    windows = {}
    context = MagicMock()
    context.get_main_window.return_value = window
    context.current_molecule = Chem.MolFromSmiles("CCO")
    context.get_window.side_effect = windows.get
    context.register_window.side_effect = windows.__setitem__
    with patch.object(plugin, "ask_conditions",
                      return_value=("CDCl3", correlation.GEOMETRY_ENSEMBLE)):
        plugin.run_prediction(context)
        assert plugin._worker is not None
    clock = QElapsedTimer()
    clock.start()
    while plugin._worker is not None and clock.elapsed() < 30000:
        app.processEvents()
    assert plugin._worker is None
    dialog = windows[plugin.RESULT_WINDOW]
    assert dialog.isVisible()
    dialog.close()


@pytest.mark.parametrize("drawn, differs", [("OCC", False), ("CCN", True), (None, False)])
def test_edited_drawing_is_reported_before_the_prediction(drawn, differs):
    data = SimpleNamespace(atoms={0: {}} if drawn else {},
                           to_rdkit_mol=lambda: Chem.MolFromSmiles(drawn))
    context = MagicMock()
    context.current_molecule = Chem.MolFromSmiles("CCO")
    window = context.get_main_window.return_value
    window.state_manager.data = data
    with patch.object(plugin, "ask_conditions", return_value=None) as ask:
        plugin.run_prediction(context)
    assert ask.call_args.args == (window, differs)
