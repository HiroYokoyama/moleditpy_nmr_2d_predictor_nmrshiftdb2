"""Result window: the 2D spectrum, the correlation table and the 3D highlight."""

import csv
import logging

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
import numpy as np
from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QMessageBox,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)
from rdkit import Chem

from . import correlation, database

LOG = logging.getLogger(__name__)

HEADERS = ["F2 (1H)", "F2 / ppm", "F1", "F1 / ppm", "Path", "J / Hz", "H-H / Å",
           "Strength", "Shift source"]
POSITIVE, NEGATIVE, SELECTED = "#1f5fa8", "#c0392b", "#f39c12"
MARGIN_PPM = {"H": 0.5, "C": 8.0}
CLICK_PIXELS = 14
ACTOR = "nmr2d_"
PTABLE = Chem.GetPeriodicTable()
#: MoleditPy draws ball-and-stick atoms at 0.3 of the van der Waals radius; the
#: highlight has to be larger to be seen around them.
HIGHLIGHT_SCALE = 0.3 * 1.4

LEGENDS = {
    "HSQC": "Blue: CH, CH3 · Red: CH2 (multiplicity-edited)",
    "HMBC": "2J and 3J(CH). One-bond and four-bond peaks are not shown.",
    "COSY": "Off-diagonal: J-coupled protons · Grey: diagonal",
    "NOESY": "Off-diagonal: protons close in space · Grey: diagonal. The NOE sign is not modelled.",
}


def atom_label(mol, atoms):
    """'H8,9,10 (C0)' for protons, 'C2,7' for carbons."""
    symbol = mol.GetAtomWithIdx(atoms[0]).GetSymbol()
    text = symbol + ",".join(map(str, atoms))
    if symbol == "H":
        parents = sorted({mol.GetAtomWithIdx(i).GetNeighbors()[0].GetIdx() for i in atoms})
        text += " (C" + ",".join(map(str, parents)) + ")"
    return text


def shift_source(result, peak):
    """Where the two shifts come from: the solvent, all solvents, or nowhere."""
    parts = []
    for axis in ("f2", "f1"):
        row = result["shifts"].get(peak[axis + "_atoms"][0])
        if row is None:
            text = "no reference"
        elif row["method"] == "pooled_environment":
            text = "all solvents"
        else:
            text = result["solvent"]
        if text not in parts:
            parts.append(text)
    return " / ".join(parts)


def table_row(result, peak):
    def number(value, digits):
        return "" if value is None else f"{value:.{digits}f}"

    mol = result["mol_with_h"]
    return [atom_label(mol, peak["f2_atoms"]), number(peak["f2_ppm"], 2),
            atom_label(mol, peak["f1_atoms"]),
            number(peak["f1_ppm"], 1 if peak["experiment"] in ("HSQC", "HMBC") else 2),
            peak["path"], number(peak["j"], 1), number(peak["distance"], 2),
            peak["strength"] + (" (on diagonal)" if peak["diagonal"] else ""),
            shift_source(result, peak)]


class ResultDialog(QDialog):
    def __init__(self, parent, result, context):
        super().__init__(parent)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.setWindowTitle("2D NMR Correlations (nmrshiftdb2)")
        self.resize(900, 860)
        self.result, self.context = result, context
        self._source_mol = context.current_molecule
        self._selected = []
        self._plotter = None
        self._actors = []

        layout = QVBoxLayout(self)
        controls = QHBoxLayout()
        controls.addWidget(QLabel("Experiment:"))
        self.experiment = QComboBox()
        self.experiment.addItems(list(correlation.EXPERIMENTS))
        controls.addWidget(self.experiment)
        self.weak = QCheckBox("Show weak")
        self.weak.setChecked(True)
        controls.addWidget(self.weak)
        self.cutoff_label = QLabel("NOE up to:")
        controls.addWidget(self.cutoff_label)
        self.cutoff = QDoubleSpinBox()
        self.cutoff.setRange(2.0, correlation.NOE_MAX)
        self.cutoff.setSingleStep(0.5)
        self.cutoff.setDecimals(1)
        self.cutoff.setSuffix(" Å")
        self.cutoff.setValue(correlation.NOE_MAX)
        controls.addWidget(self.cutoff)
        controls.addStretch()
        controls.addWidget(QLabel(f"{result['solvent']} · {result['geometry']}"))
        layout.addLayout(controls)

        self.figure = Figure(figsize=(6, 5))
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setMinimumHeight(320)
        layout.addWidget(NavigationToolbar2QT(self.canvas, self))
        splitter = QSplitter(Qt.Orientation.Vertical)
        splitter.addWidget(self.canvas)
        self.table = QTableWidget(0, len(HEADERS))
        self.table.setHorizontalHeaderLabels(HEADERS)
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        header.setStretchLastSection(True)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        splitter.addWidget(self.table)
        splitter.setSizes([520, 220])
        layout.addWidget(splitter, 1)

        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setStyleSheet("font-weight: bold;")
        layout.addWidget(self.status)
        notes = QLabel(" ".join(result["notes"]))
        notes.setWordWrap(True)
        notes.setVisible(bool(result["notes"]))
        layout.addWidget(notes)

        buttons = QHBoxLayout()
        for text, slot in (("Unselect", self.table.clearSelection), ("Export CSV", self.export_csv)):
            button = QPushButton(text)
            button.setAutoDefault(False)
            button.clicked.connect(slot)
            buttons.addWidget(button)
        buttons.addStretch()
        credit = QLabel(f'Reference data: nmrshiftdb2 · <a href="{database.DATA_LICENSE_URL}">'
                        "Database License</a>")
        credit.setOpenExternalLinks(True)
        buttons.addWidget(credit)
        close = QPushButton("Close")
        close.setAutoDefault(False)
        close.clicked.connect(self.close)
        buttons.addWidget(close)
        layout.addLayout(buttons)

        self.experiment.currentTextChanged.connect(self.refresh)
        self.weak.toggled.connect(self.refresh)
        self.cutoff.valueChanged.connect(self.refresh)
        self.table.itemSelectionChanged.connect(self._on_selection)
        self.canvas.mpl_connect("button_press_event", self._on_click)
        self.timer = QTimer(self)
        self.timer.timeout.connect(self._check_source)
        self.timer.start(500)
        self.refresh()

    # --- Data ------------------------------------------------------------

    def refresh(self, *_args):
        """Show the chosen experiment with the current filters."""
        name = self.experiment.currentText()
        for widget in (self.cutoff, self.cutoff_label):
            widget.setVisible(name == "NOESY")
        self.peaks = [
            p for p in self.result["peaks"][name]
            if (self.weak.isChecked() or p["strength"] != "weak")
            and (p["distance"] is None or p["distance"] <= self.cutoff.value())
        ]
        self.table.blockSignals(True)
        self.table.clearSelection()
        self.table.setRowCount(len(self.peaks))
        for row, peak in enumerate(self.peaks):
            for column, text in enumerate(table_row(self.result, peak)):
                self.table.setItem(row, column, QTableWidgetItem(text))
        self.table.blockSignals(False)
        self._selected = []
        self._clear_3d()
        self._plot()
        self._show_summary()

    def _show_summary(self):
        unplaced = sum(not self._placed(p) for p in self.peaks)
        text = f"{len(self.peaks)} correlations. {LEGENDS[self.experiment.currentText()]}"
        if any(self._placed(p) and p["pooled"] for p in self.peaks):
            text += " Dashed: a shift estimated from all solvents."
        if unplaced:
            text += f" {unplaced} without a reference shift are listed in the table only."
        self.status.setText(text)

    @staticmethod
    def _placed(peak):
        return peak["f2_ppm"] is not None and peak["f1_ppm"] is not None

    # --- Spectrum --------------------------------------------------------

    def _shifts(self, symbol):
        """Shifts on an axis; for protons only those bound to carbon exist."""
        return sorted({row["ppm"] for row in self.result["shifts"].values()
                       if row["atom"] == symbol})

    def _plot(self):
        name = self.experiment.currentText()
        vertical = "C" if name in ("HSQC", "HMBC") else "H"
        self.figure.clear()
        grid = self.figure.add_gridspec(2, 2, width_ratios=(1, 7), height_ratios=(1, 7),
                                        wspace=0.03, hspace=0.03, left=0.05, right=0.9,
                                        top=0.97, bottom=0.14)
        self.axes = ax = self.figure.add_subplot(grid[1, 1])
        top = self.figure.add_subplot(grid[0, 1], sharex=ax)
        side = self.figure.add_subplot(grid[1, 0], sharey=ax)
        for axis in (top, side):
            axis.axis("off")
        x, y = self._shifts("H"), self._shifts(vertical)
        top.vlines(x, 0, 1, color="black", linewidth=1)
        side.hlines(y, 0, 1, color="black", linewidth=1)
        # Baselines, just inside the frame so that they are not clipped.
        top.axhline(0, color="black", linewidth=1)
        side.axvline(0, color="black", linewidth=1)
        top.set_ylim(-0.05, 1.05)
        side.set_xlim(1.05, -0.05)
        self._drawn = []
        if name in ("COSY", "NOESY"):
            ax.plot([-50, 50], [-50, 50], color="lightgrey", linewidth=0.8, zorder=1)
            ax.scatter(x, x, s=60, color="lightgrey", edgecolors="grey", zorder=2)
        for index, peak in enumerate(self.peaks):
            if not self._placed(peak) or peak["diagonal"]:
                continue
            spots = [(peak["f2_ppm"], peak["f1_ppm"])]
            if vertical == "H":
                spots.append(spots[0][::-1])
            color = POSITIVE if peak["sign"] > 0 else NEGATIVE
            for spot in spots:
                self._drawn.append((*spot, index))
                # Hollow and dashed: at least one shift is an all-solvent estimate.
                ax.scatter(*spot, s=40 + 160 * peak["intensity"], zorder=3,
                           facecolors="none" if peak["pooled"] else color, edgecolors=color,
                           linestyle="--" if peak["pooled"] else "-",
                           linewidth=1.3, alpha=0.75)
        for values, symbol, setter in ((x, "H", ax.set_xlim), (y, vertical, ax.set_ylim)):
            margin = MARGIN_PPM[symbol]
            setter((max(values) + margin, min(values) - margin) if values
                   else ((10, 0) if symbol == "H" else (200, 0)))
        if not self._drawn:
            ax.text(0.5, 0.5, "No correlation can be placed", ha="center", transform=ax.transAxes)
        ax.set_xlabel("F2: 1H / ppm")
        ax.set_ylabel(f"F1: {'13C' if vertical == 'C' else '1H'} / ppm")
        ax.yaxis.tick_right()
        ax.yaxis.set_label_position("right")
        ax.grid(True, linestyle=":", alpha=0.4)
        self.figure.text(0.01, 0.99, f"{name}\n{self.result['solvent']}", va="top", fontsize=9)
        self.figure.text(0.01, 0.005, f"{database.ATTRIBUTION}\n{database.DATA_LICENSE_URL}",
                         fontsize=5, va="bottom")
        self._marker = ax.scatter([], [], s=320, facecolors="none", edgecolors=SELECTED,
                                  linewidth=2.5, zorder=4)
        self.canvas.draw_idle()

    def _on_click(self, event):
        if event.inaxes is not self.axes or not self._drawn or event.button != 1:
            return
        if self.canvas.toolbar is not None and self.canvas.toolbar.mode:
            return  # zooming or panning
        spots = np.array([spot[:2] for spot in self._drawn])
        distances = np.hypot(*(self.axes.transData.transform(spots) - (event.x, event.y)).T)
        nearest = distances.min()
        self.table.clearSelection()
        if nearest > CLICK_PIXELS:
            return
        rows = {self._drawn[i][2] for i in np.flatnonzero(distances <= nearest + 1.0)}
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.MultiSelection)
        for row in rows:
            self.table.selectRow(row)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.table.scrollToItem(self.table.item(min(rows), 0))

    def _on_selection(self):
        rows = sorted({index.row() for index in self.table.selectionModel().selectedRows()})
        self._selected = [self.peaks[row] for row in rows]
        spots = [spot[:2] for spot in self._drawn if spot[2] in rows]
        self._marker.set_offsets(spots if spots else np.empty((0, 2)))
        self.canvas.draw_idle()
        if not self._selected:
            self._show_summary()
        else:
            peak = self._selected[0]
            cells = table_row(self.result, peak)
            value = f"{cells[5]} Hz" if peak["j"] is not None else f"{cells[6]} Å"
            text = f"{cells[0]} – {cells[2]}: {peak['path']}, {value}, {cells[7]}"
            if len(self._selected) > 1:
                text += f"  (+{len(self._selected) - 1} more at this position)"
            self.status.setText(text)
        self._highlight_3d()

    # --- 3D view ---------------------------------------------------------

    def _check_source(self):
        """The atom indices are meaningless once another molecule is loaded."""
        if self.context.current_molecule is not self._source_mol:
            self.timer.stop()
            self._clear_3d()
            self.status.setText("Structure changed since prediction - re-run the prediction.")

    def _position(self, index):
        mol = self._source_mol
        if mol.GetNumConformers() and index < mol.GetNumAtoms():
            return np.array(mol.GetConformer().GetAtomPosition(index))
        return np.array(self.result["mol_with_h"].GetConformer().GetAtomPosition(index))

    def _highlight_3d(self):
        """Spheres on both nuclei and a line between the closest pair."""
        self._clear_3d()
        if (not self._selected or not self.result["mol_with_h"].GetNumConformers()
                or self.context.current_molecule is not self._source_mol):
            return
        try:
            import pyvista as pv

            plotter = self._plotter = self.context.plotter
            labels = {}
            for n, peak in enumerate(self._selected):
                ends = []
                for axis, color in (("f2_atoms", "red"), ("f1_atoms", "dodgerblue")):
                    points = [self._position(i) for i in peak[axis]]
                    ends.append(points)
                    for index, point in zip(peak[axis], points):
                        symbol = self.result["mol_with_h"].GetAtomWithIdx(index).GetSymbol()
                        self._add(pv.Sphere(radius=PTABLE.GetRvdw(symbol) * HIGHLIGHT_SCALE,
                                            center=point),
                                  f"{axis}_{index}", color=color, opacity=0.5)
                        ppm = peak[axis.replace("atoms", "ppm")]
                        labels[index] = (point, f"{symbol}{index}" if ppm is None
                                         else f"{symbol}{index}\n{ppm:.2f}")
                a, b = min(((a, b) for a in ends[0] for b in ends[1]),
                           key=lambda pair: np.linalg.norm(pair[0] - pair[1]))
                self._add(pv.Line(a, b), f"line_{n}", color=SELECTED, line_width=5)
            plotter.add_point_labels(
                [point for point, _ in labels.values()], [text for _, text in labels.values()],
                name=ACTOR + "labels", font_size=12, bold=True, text_color="white",
                point_size=0, shape=None, always_visible=True, reset_camera=False)
            self._actors.append(ACTOR + "labels")
            plotter.render()
        except (RuntimeError, AttributeError, ValueError):
            LOG.exception("2D NMR: the 3D highlight failed")

    def _add(self, mesh, name, **style):
        name = ACTOR + name
        # reset_camera=False keeps the user's zoom.
        self._plotter.add_mesh(mesh, name=name, pickable=False, reset_camera=False, **style)
        self._actors.append(name)

    def _clear_3d(self):
        names, self._actors = self._actors, []
        if not names:
            return
        try:
            for name in names:
                self._plotter.remove_actor(name)
            self._plotter.render()
        except (RuntimeError, AttributeError, KeyError, ValueError):
            LOG.exception("2D NMR: the 3D highlight could not be removed")

    # --- Export and cleanup ----------------------------------------------

    def export_csv(self):
        """Every correlation of all four experiments, regardless of the filters."""
        path, _ = QFileDialog.getSaveFileName(self, "Save CSV", "nmr_2d_correlations.csv",
                                              "CSV Files (*.csv)")
        if not path:
            return
        try:
            with open(path, "w", newline="", encoding="utf-8-sig") as handle:
                writer = csv.writer(handle)
                writer.writerow(["Experiment", *HEADERS])
                for name in correlation.EXPERIMENTS:
                    for peak in self.result["peaks"][name]:
                        writer.writerow([name, *table_row(self.result, peak)])
                writer.writerow([])
                for key, value in (("Attribution", database.ATTRIBUTION),
                                   ("Data license", database.DATA_LICENSE_URL),
                                   ("Solvent", self.result["solvent"]),
                                   ("Geometry", self.result["geometry"]),
                                   ("Notes", " ".join(self.result["notes"]))):
                    writer.writerow(["# " + key, value])
        except OSError as error:
            QMessageBox.critical(self, "Export Error", f"Failed to save file:\n{error}")
            return
        self.status.setText(f"Exported to {path}")

    def done(self, code):
        """Every way of closing a QDialog that is not closeEvent."""
        self._shutdown()
        super().done(code)

    def closeEvent(self, event):
        self._shutdown()
        super().closeEvent(event)

    def _shutdown(self):
        self.timer.stop()
        self._clear_3d()
