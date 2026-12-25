"""2D NMR correlation predictor for MoleditPy (HSQC, HMBC, COSY, NOESY)."""

import logging

from PySide6.QtCore import Qt, QThread, Signal
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QLabel,
    QMessageBox,
    QProgressDialog,
    QPushButton,
    QVBoxLayout,
)
from rdkit import Chem

from . import correlation, database
from ._qt_callbacks import connect_queued

PLUGIN_NAME = "NMR 2D Predictor (nmrshiftdb2)"
PLUGIN_VERSION = "0.1.1"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = (
    "Predict HSQC, HMBC, COSY and NOESY correlation peaks from the 3D structure, "
    "placed at nmrshiftdb2 reference shifts."
)
PLUGIN_CATEGORY = "Analysis"
PLUGIN_TAGS = ["NMR", "2D NMR", "Analysis"]
PLUGIN_DEPENDENCIES = []
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_LICENSE = "GPL-3.0-only"

RESULT_WINDOW = "nmr_2d_result"

#: The running worker, kept alive until its thread has finished.
_worker = None


class PredictorWorker(QThread):
    """Search shifts and correlations without blocking the window."""

    finished_signal = Signal(dict)
    error_signal = Signal(str)

    def __init__(self, mol, solvent, geometry):
        super().__init__()
        self.mol, self.solvent, self.geometry = mol, solvent, geometry

    def run(self):
        try:
            result = correlation.predict(self.mol, self.solvent, self.geometry,
                                         cancelled=self.isInterruptionRequested)
        except database.PredictionCancelled:
            return
        except Exception as error:
            logging.getLogger(__name__).exception("2D NMR prediction failed")
            self.error_signal.emit(str(error))
        else:
            self.finished_signal.emit(result)


def run_prediction(context):
    """Ask for the conditions, predict in the background, show the result."""
    global _worker
    window = context.get_main_window()
    mol = context.current_molecule
    if not mol or mol.GetNumAtoms() == 0:
        QMessageBox.warning(window, PLUGIN_NAME, "Please draw or load a molecule first.")
        return
    if _worker is not None:
        QMessageBox.information(window, PLUGIN_NAME, "A 2D NMR prediction is already running.")
        return
    conditions = ask_conditions(window, drawing_differs(window, mol))
    if conditions is None:
        return

    progress = QProgressDialog("Predicting 2D NMR correlations...", "Cancel", 0, 0, window)
    progress.setWindowModality(Qt.WindowModality.WindowModal)
    progress.setMinimumDuration(0)
    progress.show()
    worker = _worker = PredictorWorker(Chem.Mol(mol), *conditions)

    def release():
        global _worker
        _worker = None
        progress.close()
        worker.deleteLater()

    def on_success(result):
        if progress.wasCanceled() or context.current_molecule is not mol:
            return
        progress.reset()
        # Matplotlib and PyVista are only paid for when a result is shown.
        from .dialog import ResultDialog

        previous = context.get_window(RESULT_WINDOW)
        if previous is not None:
            try:
                previous.close()
            except RuntimeError:
                logging.getLogger(__name__).debug("The previous result window is already gone")
        dialog = ResultDialog(window, result, context)
        context.register_window(RESULT_WINDOW, dialog)
        dialog.show()

    def on_error(message):
        if not progress.wasCanceled():
            progress.reset()
            QMessageBox.critical(window, PLUGIN_NAME, message)

    done = (worker.finished,)
    connect_queued(worker.finished_signal, on_success, window, (dict,), cleanup=done)
    connect_queued(worker.error_signal, on_error, window, (str,), cleanup=done)
    connect_queued(worker.finished, release, cleanup=done)
    progress.canceled.connect(worker.requestInterruption)
    worker.start()


def drawing_differs(window, mol):
    """True if the 2D drawing is another compound than the 3D ``mol``."""
    data = getattr(getattr(window, "state_manager", None), "data", None)
    if not getattr(data, "atoms", None):
        return False
    drawn = data.to_rdkit_mol()
    if not isinstance(drawn, Chem.Mol):
        return False
    try:
        return len({Chem.MolToSmiles(Chem.RemoveHs(m), isomericSmiles=False)
                    for m in (drawn, mol)}) > 1
    except (ValueError, RuntimeError):
        return True


def ask_conditions(parent, drawing_changed=False):
    """``(solvent, geometry)``, or None if cancelled."""
    dialog = QDialog(parent)
    dialog.setWindowTitle("2D NMR Prediction Conditions")
    dialog.setMinimumWidth(380)
    layout = QVBoxLayout(dialog)

    def note(text, style="color: gray;"):
        label = QLabel(text)
        label.setWordWrap(True)
        label.setStyleSheet(style)
        layout.addWidget(label)

    layout.addWidget(QLabel("Reference solvent:"))
    solvent = QComboBox()
    solvent.addItems(list(database.SOLVENTS))
    layout.addWidget(solvent)
    note("Shifts missing in this solvent are estimated from all solvents and marked.")
    layout.addWidget(QLabel("Geometry for NOE distances and J:"))
    geometry = QComboBox()
    geometry.addItems(list(correlation.GEOMETRIES))
    layout.addWidget(geometry)
    note("Use the ensemble for flexible molecules, the current structure for a "
         "conformation you have optimized.")
    if drawing_changed:
        note("<b>The 2D drawing is a different structure.</b> The 3D structure is predicted; "
             "convert the drawing to 3D first to predict the drawing.", "color: #c0392b;")
    button = QPushButton("Predict")
    button.clicked.connect(dialog.accept)
    layout.addWidget(button)
    if not dialog.exec():
        return None
    return solvent.currentText(), geometry.currentText()


def initialize(context):
    """Entry point called by MoleditPy on startup."""
    context.add_menu_action("Analysis/2D NMR Prediction (nmrshiftdb2)...",
                            lambda: run_prediction(context))
