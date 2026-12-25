"""The plugin contract, with a stub and with the real PluginContext."""
import os
import sys
import unittest
from unittest.mock import MagicMock

sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(__file__), "..")))

from nmr_2d_predictor_nmrshiftdb2 import initialize, PLUGIN_NAME, PLUGIN_VERSION


# ---------------------------------------------------------------------------
# Stub PluginContext
# ---------------------------------------------------------------------------

class _StubContext:
    def __init__(self):
        self._menu_actions = []
        self._status_messages = []

    def add_menu_action(self, path, callback, **kwargs):
        self._menu_actions.append((path, callback))

    def show_status_message(self, msg, duration=0):
        self._status_messages.append((msg, duration))

    # Full standard API stubs
    def get_main_window(self): return MagicMock()
    def register_save_handler(self, fn): pass
    def register_load_handler(self, fn): pass
    def register_document_reset_handler(self, fn): pass
    def register_file_opener(self, ext, fn, priority=0): pass
    def register_drop_handler(self, fn, priority=0): pass
    def add_export_action(self, label, fn): pass
    def add_analysis_tool(self, label, fn): pass
    def add_toolbar_action(self, fn, text, icon=None, tooltip=None): pass
    def register_window(self, key, win): pass
    def get_window(self, key): return None


# ---------------------------------------------------------------------------
# Tests: metadata
# ---------------------------------------------------------------------------

class TestMetadata(unittest.TestCase):
    def test_plugin_name_contains_nmr(self):
        self.assertIn("NMR", PLUGIN_NAME)

    def test_plugin_version_is_semver(self):
        parts = PLUGIN_VERSION.split("a", 1)[0].split(".")
        self.assertEqual(len(parts), 3)
        for p in parts:
            self.assertTrue(p.isdigit(), f"Non-numeric version part: {p!r}")


# ---------------------------------------------------------------------------
# Tests: initialize contract
# ---------------------------------------------------------------------------

class TestInitialize(unittest.TestCase):
    def setUp(self):
        self.ctx = _StubContext()
        initialize(self.ctx)

    def test_registers_menu_action(self):
        self.assertGreater(len(self.ctx._menu_actions), 0)

    def test_menu_action_path_contains_nmr(self):
        paths = [p for p, _ in self.ctx._menu_actions]
        self.assertTrue(
            any("NMR" in p or "nmr" in p.lower() for p in paths),
            f"Expected NMR in menu paths, got: {paths}",
        )

    def test_menu_action_is_callable(self):
        _, callback = self.ctx._menu_actions[0]
        self.assertTrue(callable(callback))

    def test_menu_path_is_namespaced(self):
        """Menu path should use a category prefix, e.g. 'Analysis/...'."""
        path, _ = self.ctx._menu_actions[0]
        self.assertIn("/", path)


# ---------------------------------------------------------------------------
# Real PluginContext tier
# ---------------------------------------------------------------------------

_MAIN_APP_CANDIDATES = [
    os.path.normpath(
        os.path.join(os.path.dirname(__file__), "..", "..",
                     "python_molecular_editor", "moleditpy", "src")
    ),
    os.environ.get("CI_MAIN_APP_SRC", ""),
]
_MAIN_APP_SRC = next(
    (p for p in _MAIN_APP_CANDIDATES if p and os.path.isdir(p)),
    None,
)
HAS_MAIN_APP = _MAIN_APP_SRC is not None

try:
    import pytest
    _skipif = pytest.mark.skipif(
        not HAS_MAIN_APP,
        reason="main app not found; clone python_molecular_editor or set CI_MAIN_APP_SRC",
    )
except ImportError:
    def _skipif(cls):
        return unittest.skip("pytest not available")(cls)



@_skipif
class TestWithRealPluginContext(unittest.TestCase):
    """Verify initialize() works with the actual MoleditPy PluginContext."""

    @classmethod
    def setUpClass(cls):
        if not HAS_MAIN_APP:
            return
        # Load plugin_interface.py directly to avoid triggering moleditpy/__init__.py
        # which imports PySide6 and conflicts with PySide6 loaded by pytest-qt on Windows.
        import importlib.util as _ilu
        _pi_path = os.path.join(_MAIN_APP_SRC, 'moleditpy', 'plugins', 'plugin_interface.py')
        _spec = _ilu.spec_from_file_location('moleditpy.plugins.plugin_interface', _pi_path)
        _mod = _ilu.module_from_spec(_spec)
        _spec.loader.exec_module(_mod)
        cls.PluginContext = _mod.PluginContext
        mock_manager = MagicMock()
        mock_manager.get_main_window.return_value = MagicMock()
        cls.real_ctx = cls.PluginContext(mock_manager, PLUGIN_NAME)

    def test_real_initialize_does_not_raise(self):
        try:
            initialize(self.real_ctx)
        except Exception as e:
            self.fail(f"initialize(real_context) raised: {e}")

    def test_real_context_is_plugincontext_instance(self):
        self.assertIsInstance(self.real_ctx, self.PluginContext)

    def test_stub_interface_matches_real(self):
        for method in ["add_menu_action", "get_main_window"]:
            self.assertTrue(
                hasattr(self.PluginContext, method),
                f"Real PluginContext missing: {method}",
            )


if __name__ == "__main__":
    unittest.main()
