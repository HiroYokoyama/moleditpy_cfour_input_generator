"""Qt dialog smoke tests (skipped when PySide6 is unavailable)."""

import pytest

pytest.importorskip("PySide6")

from PySide6.QtCore import QEvent  # noqa: E402
from PySide6.QtWidgets import (  # noqa: E402
    QApplication,
    QFileDialog,
    QMessageBox,
)

import cfour_input_generator as plugin  # noqa: E402
from cfour_input_generator.dialog import CfourInputDialog  # noqa: E402
from cfour_input_generator.generator import Atom  # noqa: E402

H2 = [Atom("H", 0.0, 0.0, 0.0), Atom("H", 0.0, 0.0, 0.74)]


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def test_dialog_preview_is_a_zmat(app):
    dialog = CfourInputDialog(None, H2)
    text = dialog.preview.toPlainText()
    assert "*CFOUR(" in text
    assert "COORD=CARTESIAN" in text
    assert "CALC=CCSD(T)" in text  # dialog default method
    assert dialog.windowTitle() == "CFOUR Input Generator v0.2.0"
    # Single-point is the default job: opt/freq groups disabled, no warning.
    assert not dialog.opt_group.isEnabled()
    assert not dialog.freq_group.isEnabled()
    assert not dialog.warning_label.isVisible()
    dialog.close()


def test_dialog_opt_and_freq_jobs(app):
    dialog = CfourInputDialog(None, H2)
    dialog.job_combo.setCurrentIndex(1)  # geometry optimization
    assert dialog.opt_group.isEnabled()
    assert "GEO_METHOD=NR" in dialog.preview.toPlainText()
    dialog.job_combo.setCurrentIndex(2)  # harmonic frequencies
    assert dialog.freq_group.isEnabled()
    assert "VIB=FINDIF" in dialog.preview.toPlainText()
    dialog.close()


def test_dialog_warning_label_for_opt_freq(app):
    dialog = CfourInputDialog(None, H2)
    dialog.show()
    dialog.job_combo.setCurrentIndex(1)
    assert dialog.warning_label.isVisible()
    assert "single-point" in dialog.warning_label.text()
    dialog.close()


def test_dialog_expanded_controls(app):
    dialog = CfourInputDialog(None, H2)
    dialog.frozen_core_check.setChecked(True)
    dialog.props_combo.setCurrentIndex(dialog.props_combo.findData("FIRST_ORDER"))
    dialog.scf_conv_spin.setValue(10)
    text = dialog.preview.toPlainText()
    assert "FROZEN_CORE=ON" in text
    assert "PROPS=FIRST_ORDER" in text
    assert "SCF_CONV=10" in text
    dialog.close()


def test_dialog_invalid_basis_shows_error_and_disables_save(app):
    dialog = CfourInputDialog(None, [Atom("H", 0.0, 0.0, 0.0)])
    dialog.basis_combo.setCurrentText("6-31G(d)")
    assert "Cannot generate input" in dialog.preview.toPlainText()
    assert not dialog.save_button.isEnabled()
    dialog.close()


def test_dialog_settings_roundtrip(app):
    dialog = CfourInputDialog(None, H2)
    dialog.method_combo.setCurrentText("MP2")
    dialog.frozen_core_check.setChecked(True)
    settings = dialog.collect_settings()
    dialog.close()

    dialog2 = CfourInputDialog(None, H2, settings=settings)
    assert dialog2.method_combo.currentText() == "MP2"
    assert dialog2.frozen_core_check.isChecked()
    dialog2.close()


def test_dialog_charge_mult_initial_values(app):
    dialog = CfourInputDialog(None, H2, charge=-1, multiplicity=2)
    assert dialog.charge_spin.value() == -1
    assert dialog.mult_spin.value() == 2
    text = dialog.preview.toPlainText()
    assert "CHARGE=-1" in text
    assert "MULTIPLICITY=2" in text
    assert "REFERENCE=UHF" in text
    dialog.close()


class _Atom:
    def __init__(self, symbol, number, charge=0):
        self.GetSymbol = lambda: symbol
        self.GetAtomicNum = lambda: number
        self.GetFormalCharge = lambda: charge
        self.GetNumRadicalElectrons = lambda: 0


class _Position:
    def __init__(self, z):
        self.x, self.y, self.z = 0.0, 0.0, z


class _Molecule:
    """RDKit-like molecule on the z axis, without a 3D structure if z is None."""

    def __init__(self, atoms, z):
        self._atoms, self._z = atoms, z

    def GetAtoms(self):
        return self._atoms

    def GetNumAtoms(self):
        return len(self._atoms)

    def GetAtomWithIdx(self, index):
        return self._atoms[index]

    def GetNumConformers(self):
        return int(self._z is not None)

    def GetConformer(self):
        return self

    def GetAtomPosition(self, index):
        return _Position(self._z[index])


HF = _Molecule([_Atom("H", 1), _Atom("F", 9)], (0.0, 0.92))
HYDROXIDE = _Molecule([_Atom("O", 8, -1), _Atom("H", 1)], (0.0, 0.97))


class _Context:
    def __init__(self, molecule):
        self.current_molecule = molecule
        self.window = None

    def add_export_action(self, label, callback):
        self.open = callback

    def get_main_window(self):
        return None

    def get_window(self, window_id):
        return self.window

    def register_window(self, window_id, window):
        self.window = window


@pytest.fixture
def open_with(app, monkeypatch):
    """Open the dialog from the menu entry of a host with this molecule."""
    contexts = []
    monkeypatch.setattr(plugin, "_context", None)
    monkeypatch.setattr(plugin, "current_settings", {})
    monkeypatch.setattr(plugin, "_save_settings", lambda settings: None)

    def start(molecule):
        context = _Context(molecule)
        contexts.append(context)
        plugin.initialize(context)
        context.open()
        return context, context.window

    yield start
    for context in contexts:
        context.window.close()


@pytest.mark.parametrize(
    "molecule, reason",
    [
        (None, "No molecule is loaded"),
        (_Molecule([_Atom("*", 0), _Atom("H", 1)], (0.0, 1.0)), "Unknown element"),
        (_Molecule([_Atom("H", 1)], None), "no 3D structure"),
    ],
)
def test_no_example_is_offered_for_an_unreadable_molecule(open_with, molecule, reason):
    _context, dialog = open_with(molecule)
    assert reason in dialog.info_label.text()
    assert reason in dialog.preview.toPlainText()
    assert "*CFOUR(" not in dialog.preview.toPlainText()
    assert not dialog.save_button.isEnabled()
    assert not dialog.submit_button.isEnabled()


def test_open_window_follows_the_molecule(open_with):
    context, dialog = open_with(HF)
    assert "F 0.00000000 0.00000000 0.92000000" in dialog.preview.toPlainText()
    context.current_molecule = HYDROXIDE
    context.open()
    assert context.window is dialog
    text = dialog.preview.toPlainText()
    assert "O 0.0" in text
    assert "CHARGE=-1" in text

    dialog.charge_spin.setValue(1)
    context.current_molecule = _Molecule(HYDROXIDE.GetAtoms(), (0.0, 1.5))
    QApplication.sendEvent(dialog, QEvent(QEvent.Type.WindowActivate))
    text = dialog.preview.toPlainText()
    assert "1.50000000" in text
    assert "CHARGE=1" in text  # typed for these atoms

    context.current_molecule = None
    QApplication.sendEvent(dialog, QEvent(QEvent.Type.WindowActivate))
    assert dialog.preview.toPlainText() == text
    assert "earlier molecule" in dialog.info_label.text()


def test_saving_writes_the_molecule_as_it_is_now(open_with, monkeypatch, tmp_path):
    path = tmp_path / "ZMAT"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *args: (str(path), ""))
    monkeypatch.setattr(QMessageBox, "information", lambda *args: None)
    context, dialog = open_with(HF)
    context.current_molecule = HYDROXIDE
    dialog.save_file()
    assert "CHARGE=-1" in path.read_text(encoding="utf-8")


def test_unlisted_basis_can_be_typed(app):
    dialog = CfourInputDialog(None, H2)
    dialog.basis_combo.setCurrentText("PWCVTZ")
    assert "BASIS=PWCVTZ" in dialog.preview.toPlainText()
    assert dialog.save_button.isEnabled()
    assert "GENBAS" in dialog.warning_label.text()
    dialog.close()


def test_ghost_atom_is_refused(open_with):
    ghost = _Atom("H", 1)
    ghost.HasProp = lambda name: name == "custom_symbol"
    ghost.GetProp = lambda name: "H:"
    atoms, problem = plugin.read_atoms(_Molecule([ghost, _Atom("F", 9)], (0.0, 0.92)))
    assert atoms == []
    assert "ghost atoms" in problem
