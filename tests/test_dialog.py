"""Qt dialog smoke tests (skipped when PySide6 is unavailable)."""

import pytest

pytest.importorskip("PySide6")

from PySide6.QtWidgets import QApplication  # noqa: E402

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
    assert dialog.windowTitle() == "CFOUR Input Generator v0.1.0"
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
    dialog.basis_combo.setCurrentText("not-a-basis")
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
    dialog = CfourInputDialog(None, H2, charge=-1, multiplicity=3)
    assert dialog.charge_spin.value() == -1
    assert dialog.mult_spin.value() == 3
    text = dialog.preview.toPlainText()
    assert "CHARGE=-1" in text
    assert "MULTIPLICITY=3" in text
    assert "REFERENCE=UHF" in text
    dialog.close()
