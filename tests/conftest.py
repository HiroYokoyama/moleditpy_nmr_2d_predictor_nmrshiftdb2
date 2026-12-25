"""Real Qt and Matplotlib run offscreen; only the PyVista 3D view is replaced."""

import os
from pathlib import Path
import sys
from unittest.mock import MagicMock

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ["QT_API"] = "pyside6"  # Matplotlib must not pick an installed PyQt
sys.modules["pyvista"] = MagicMock()
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pytest  # noqa: E402


@pytest.fixture(scope="session")
def app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])
