"""PySide6 dialog for the CFOUR Input Generator plugin.

Layout follows the house style of the other MoleditPy input
generators: QGroupBox sections, a live preview group, and a
"Save Input..." button (plus "Submit to Cluster..." when the Job
Manager plugin is installed).
"""

from __future__ import annotations

import os

from PySide6.QtCore import QEvent
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
)

from . import PLUGIN_NAME, PLUGIN_VERSION, find_job_manager
from .generator import (
    ABCDTYPES,
    BASES,
    CC_PROGRAMS,
    FD_CALCTYPES,
    FREQ_MODES,
    GEO_METHODS,
    METHODS,
    PROPS,
    REFERENCES,
    CfourError,
    CfourOptions,
    generate_zmat,
    job_warnings,
)

_JOB_ITEMS = [
    ("sp", "Single point"),
    ("opt", "Geometry optimization"),
    ("freq", "Harmonic frequencies"),
]


def _unset_spin(maximum=100000):
    spin = QSpinBox()
    spin.setRange(0, maximum)
    spin.setSpecialValueText("default")
    return spin


class CfourInputDialog(QDialog):
    """Dialog that builds a CFOUR ZMAT file for the current molecule."""

    saved_path = None  # the last file written by save_file
    _saved_preview = None  # the preview text when it was written

    def __init__(self, parent=None, atoms=None, filename=None, charge=0,
                 multiplicity=1, settings=None, read_editor=None):
        super().__init__(parent)
        self.setWindowTitle(f"{PLUGIN_NAME} v{PLUGIN_VERSION}")
        self.resize(680, 760)
        self.setSizeGripEnabled(True)
        self._read_editor = read_editor
        self._loaded_state = None
        self._problem = "No molecule is loaded"
        if read_editor is not None:
            self._loaded_state = read_editor()
            atoms, self._problem, (charge, multiplicity), _ = self._loaded_state
        self._atoms = list(atoms or [])
        self.filename = filename
        self._quiet_save = False

        layout = QVBoxLayout(self)

        self.info_label = QLabel()
        self.info_label.setWordWrap(True)
        self._show_info()
        layout.addWidget(self.info_label)

        # --- Calculation settings ---
        calc_group = QGroupBox("Calculation Settings")
        form = QFormLayout(calc_group)

        self.title_edit = QLineEdit("CFOUR calculation")
        form.addRow("Title:", self.title_edit)

        self.job_combo = QComboBox()
        for value, label in _JOB_ITEMS:
            self.job_combo.addItem(label, value)
        form.addRow("Job:", self.job_combo)

        self.method_combo = QComboBox()
        self.method_combo.addItems(list(METHODS))
        self.method_combo.setCurrentText("CCSD(T)")
        form.addRow("Method (CALC):", self.method_combo)

        self.basis_combo = QComboBox()
        self.basis_combo.addItems(BASES)
        self.basis_combo.setEditable(True)
        self.basis_combo.setCurrentText("PVDZ")
        form.addRow("Basis Set (BASIS):", self.basis_combo)

        self.reference_combo = QComboBox()
        self.reference_combo.addItem("Auto", None)
        for ref in REFERENCES:
            self.reference_combo.addItem(ref, ref)
        form.addRow("Reference:", self.reference_combo)

        self.props_combo = QComboBox()
        self.props_combo.addItem("None", None)
        for prop in PROPS:
            self.props_combo.addItem(prop, prop)
        form.addRow("Properties (PROPS):", self.props_combo)

        self.frozen_core_check = QCheckBox("Frozen core (FROZEN_CORE=ON)")
        form.addRow("", self.frozen_core_check)

        self.symmetry_check = QCheckBox("Use symmetry (SYMMETRY)")
        self.symmetry_check.setChecked(True)
        form.addRow("", self.symmetry_check)

        self.spherical_check = QCheckBox("Spherical harmonics (SPHERICAL)")
        self.spherical_check.setChecked(True)
        form.addRow("", self.spherical_check)

        self.abcdtype_combo = QComboBox()
        self.abcdtype_combo.addItem("Default", None)
        for value in ABCDTYPES:
            self.abcdtype_combo.addItem(value, value)
        form.addRow("ABCDTYPE:", self.abcdtype_combo)

        self.cc_program_combo = QComboBox()
        self.cc_program_combo.addItem("Default", None)
        for value in CC_PROGRAMS:
            self.cc_program_combo.addItem(value, value)
        form.addRow("CC_PROGRAM:", self.cc_program_combo)

        self.memory_spin = _unset_spin(10**9)
        self.memory_spin.setSuffix(" MB")
        form.addRow("Memory (MEMORY_SIZE):", self.memory_spin)

        layout.addWidget(calc_group)

        # --- Molecular state ---
        mol_group = QGroupBox("Molecular State")
        mol_layout = QHBoxLayout(mol_group)
        self.charge_spin = QSpinBox()
        self.charge_spin.setRange(-10, 10)
        self.charge_spin.setValue(charge)
        self.mult_spin = QSpinBox()
        self.mult_spin.setRange(1, 10)
        self.mult_spin.setValue(multiplicity)
        mol_layout.addWidget(QLabel("Charge:"))
        mol_layout.addWidget(self.charge_spin)
        mol_layout.addWidget(QLabel("Multiplicity:"))
        mol_layout.addWidget(self.mult_spin)
        layout.addWidget(mol_group)

        # --- Convergence ---
        conv_group = QGroupBox("Convergence")
        conv_form = QFormLayout(conv_group)
        self.scf_conv_spin = _unset_spin(15)
        conv_form.addRow("SCF_CONV (10^-N):", self.scf_conv_spin)
        self.scf_maxcyc_spin = _unset_spin()
        conv_form.addRow("SCF_MAXCYC:", self.scf_maxcyc_spin)
        self.cc_conv_spin = _unset_spin(15)
        conv_form.addRow("CC_CONV (10^-N):", self.cc_conv_spin)
        self.cc_maxcyc_spin = _unset_spin()
        conv_form.addRow("CC_MAXCYC:", self.cc_maxcyc_spin)
        self.lineq_conv_spin = _unset_spin(15)
        conv_form.addRow("LINEQ_CONV (10^-N):", self.lineq_conv_spin)
        layout.addWidget(conv_group)

        # --- Geometry optimization ---
        self.opt_group = QGroupBox("Geometry Optimization")
        opt_form = QFormLayout(self.opt_group)
        self.geo_method_combo = QComboBox()
        self.geo_method_combo.addItems(GEO_METHODS)
        opt_form.addRow("GEO_METHOD:", self.geo_method_combo)
        self.geo_conv_spin = _unset_spin(15)
        opt_form.addRow("GEO_CONV (10^-N):", self.geo_conv_spin)
        self.geo_maxcyc_spin = _unset_spin()
        opt_form.addRow("GEO_MAXCYC:", self.geo_maxcyc_spin)
        self.geo_maxstep_spin = _unset_spin()
        self.geo_maxstep_spin.setSuffix(" millibohr")
        opt_form.addRow("GEO_MAXSTEP:", self.geo_maxstep_spin)
        layout.addWidget(self.opt_group)

        # --- Harmonic frequencies ---
        self.freq_group = QGroupBox("Harmonic Frequencies")
        freq_form = QFormLayout(self.freq_group)
        self.freq_mode_combo = QComboBox()
        self.freq_mode_combo.addItems(FREQ_MODES)
        self.freq_mode_combo.setCurrentText("FINDIF")
        freq_form.addRow("VIB:", self.freq_mode_combo)
        self.fd_calctype_combo = QComboBox()
        self.fd_calctype_combo.addItem("Default", None)
        for value in FD_CALCTYPES:
            self.fd_calctype_combo.addItem(value, value)
        freq_form.addRow("FD_CALCTYPE:", self.fd_calctype_combo)
        self.fd_stepsize_spin = _unset_spin(1000)
        freq_form.addRow("FD_STEPSIZE:", self.fd_stepsize_spin)
        self.fd_project_combo = QComboBox()
        self.fd_project_combo.addItem("Default", None)
        self.fd_project_combo.addItem("On", True)
        self.fd_project_combo.addItem("Off", False)
        freq_form.addRow("FD_PROJECT:", self.fd_project_combo)
        layout.addWidget(self.freq_group)

        # --- Remarks that do not stop the job ---
        self.warning_label = QLabel()
        self.warning_label.setWordWrap(True)
        self.warning_label.setStyleSheet("color: #b58900;")
        layout.addWidget(self.warning_label)

        # --- Preview ---
        preview_group = QGroupBox("Preview")
        preview_layout = QVBoxLayout(preview_group)
        self.preview = QPlainTextEdit()
        self.preview.setReadOnly(True)
        self.preview.setMinimumHeight(200)
        self.preview.setLineWrapMode(QPlainTextEdit.NoWrap)
        preview_layout.addWidget(self.preview, 1)
        layout.addWidget(preview_group, 1)

        # --- Buttons ---
        buttons = QDialogButtonBox()
        self.save_button = buttons.addButton(
            "Save Input...", QDialogButtonBox.ButtonRole.AcceptRole
        )
        self.save_button.clicked.connect(self.save_file)
        self.submit_button = QPushButton("Submit to Cluster...")
        self.submit_button.setToolTip(
            "Save the input and hand it to the Job Manager plugin, which "
            "uploads and submits it to a remote cluster."
        )
        self.submit_button.clicked.connect(self.submit_to_cluster)
        # Only meaningful with Job Manager installed; otherwise hidden.
        self.submit_button.setVisible(find_job_manager(self.parent()) is not None)
        buttons.addButton(self.submit_button, QDialogButtonBox.ButtonRole.ActionRole)
        close_button = buttons.addButton(QDialogButtonBox.StandardButton.Close)
        close_button.clicked.connect(self.reject)
        layout.addWidget(buttons)

        if settings:
            self.apply_settings(settings)

        self._connect_signals()
        self.job_combo.currentIndexChanged.connect(self._update_job_groups)
        self._update_job_groups()
        self._refresh()

    # -- settings -----------------------------------------------------
    def collect_settings(self):
        return {
            "method": self.method_combo.currentText(),
            "basis": self.basis_combo.currentText(),
            "props": self.props_combo.currentData(),
            "frozen_core": self.frozen_core_check.isChecked(),
            "abcdtype": self.abcdtype_combo.currentData(),
            "cc_program": self.cc_program_combo.currentData(),
            "freq_mode": self.freq_mode_combo.currentText(),
            "geo_method": self.geo_method_combo.currentText(),
        }

    def apply_settings(self, settings):
        if settings.get("method") in METHODS:
            self.method_combo.setCurrentText(settings["method"])
        if settings.get("basis"):
            self.basis_combo.setCurrentText(str(settings["basis"]))
        if settings.get("props") in PROPS:
            self.props_combo.setCurrentIndex(self.props_combo.findData(settings["props"]))
        self.frozen_core_check.setChecked(bool(settings.get("frozen_core", False)))
        if settings.get("abcdtype") in ABCDTYPES:
            self.abcdtype_combo.setCurrentIndex(
                self.abcdtype_combo.findData(settings["abcdtype"])
            )
        if settings.get("cc_program") in CC_PROGRAMS:
            self.cc_program_combo.setCurrentIndex(
                self.cc_program_combo.findData(settings["cc_program"])
            )
        if settings.get("freq_mode") in FREQ_MODES:
            self.freq_mode_combo.setCurrentText(settings["freq_mode"])
        if settings.get("geo_method") in GEO_METHODS:
            self.geo_method_combo.setCurrentText(settings["geo_method"])

    # -- wiring -------------------------------------------------------
    def _connect_signals(self):
        for widget in (
            self.method_combo, self.basis_combo,
            self.reference_combo, self.props_combo, self.abcdtype_combo,
            self.cc_program_combo, self.geo_method_combo, self.freq_mode_combo,
            self.fd_calctype_combo, self.fd_project_combo, self.job_combo,
        ):
            if widget is None:
                continue
            widget.currentIndexChanged.connect(self._refresh)
            widget.currentTextChanged.connect(self._refresh)
        self.title_edit.textChanged.connect(self._refresh)
        for check in (self.frozen_core_check, self.symmetry_check, self.spherical_check):
            check.toggled.connect(self._refresh)
        for spin in (
            self.charge_spin, self.mult_spin, self.memory_spin,
            self.scf_conv_spin, self.scf_maxcyc_spin, self.cc_conv_spin,
            self.cc_maxcyc_spin, self.lineq_conv_spin, self.geo_conv_spin,
            self.geo_maxcyc_spin, self.geo_maxstep_spin, self.fd_stepsize_spin,
        ):
            spin.valueChanged.connect(self._refresh)

    def _update_job_groups(self):
        job = self.job_combo.currentData()
        self.opt_group.setEnabled(job == "opt")
        self.freq_group.setEnabled(job == "freq")

    # -- molecule -----------------------------------------------------
    def _show_info(self, gone=""):
        if gone:
            text = f"{gone}. The input still has the earlier molecule."
        elif self._atoms:
            text = f"Current molecule: {len(self._atoms)} atom(s)"
        else:
            text = self._problem
        self.info_label.setText(text)
        self.info_label.setStyleSheet("color: #b35900;" if gone else "")

    def follow_molecule(self):
        """Take over the editor's molecule if it is not the one shown any more.

        Nothing tells the dialog about an edit in the main window, so this
        runs when the window becomes active, from the menu and before saving.
        """
        if self._read_editor is None:
            return
        state = self._read_editor()
        atoms, problem, (charge, multiplicity), signature = state
        if self._atoms and not atoms:
            self._show_info(gone=problem)
            return
        if state != self._loaded_state:
            # A charge typed for these atoms outlives a moved atom.
            if signature != self._loaded_state[3]:
                self.charge_spin.setValue(charge)
                self.mult_spin.setValue(multiplicity)
            self._atoms, self._problem = list(atoms), problem
            self._loaded_state = state
            self._refresh()
        self._show_info()

    def event(self, event):
        """Coming back from the main window: show the molecule as it is now."""
        handled = super().event(event)
        if event.type() == QEvent.Type.WindowActivate and self.isVisible():
            self.follow_molecule()
        return handled

    # -- generation ---------------------------------------------------
    def current_options(self):
        """Build a CfourOptions from the current widget values."""
        return CfourOptions(
            title=self.title_edit.text(),
            method=self.method_combo.currentText(),
            basis=self.basis_combo.currentText().strip(),
            job=self.job_combo.currentData() or "sp",
            charge=self.charge_spin.value(),
            multiplicity=self.mult_spin.value(),
            reference=self.reference_combo.currentData(),
            props=self.props_combo.currentData(),
            frozen_core=self.frozen_core_check.isChecked(),
            symmetry=self.symmetry_check.isChecked(),
            spherical=self.spherical_check.isChecked(),
            abcdtype=self.abcdtype_combo.currentData(),
            cc_program=self.cc_program_combo.currentData(),
            memory_size=self.memory_spin.value() or None,
            memory_unit="MB",
            scf_conv=self.scf_conv_spin.value() or None,
            scf_maxcyc=self.scf_maxcyc_spin.value() or None,
            cc_conv=self.cc_conv_spin.value() or None,
            cc_maxcyc=self.cc_maxcyc_spin.value() or None,
            lineq_conv=self.lineq_conv_spin.value() or None,
            geo_method=self.geo_method_combo.currentText(),
            geo_conv=self.geo_conv_spin.value() or None,
            geo_maxcyc=self.geo_maxcyc_spin.value() or None,
            geo_maxstep=self.geo_maxstep_spin.value() or None,
            freq_mode=self.freq_mode_combo.currentText(),
            fd_calctype=self.fd_calctype_combo.currentData(),
            fd_stepsize=self.fd_stepsize_spin.value() or None,
            fd_project=self.fd_project_combo.currentData(),
        )

    def _refresh(self):
        options = self.current_options()
        warnings = job_warnings(options)
        self.warning_label.setText("\n".join(warnings))
        self.warning_label.setVisible(bool(warnings))
        try:
            if not self._atoms:
                raise CfourError(self._problem)
            text = generate_zmat(self._atoms, options)
        except CfourError as exc:
            self._generation_error = str(exc)
            self.preview.setPlainText(f"Cannot generate input:\n{exc}")
            self.save_button.setEnabled(False)
            self.submit_button.setEnabled(False)
            return
        self._generation_error = None
        self.save_button.setEnabled(True)
        self.submit_button.setEnabled(True)
        self.preview.setPlainText(text)

    # -- save / submit --------------------------------------------------
    def save_file(self):
        self.follow_molecule()
        if getattr(self, "_generation_error", None):
            QMessageBox.warning(self, "Invalid CFOUR input", self._generation_error)
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Save CFOUR Input", "ZMAT", "CFOUR Input (ZMAT);;All Files (*)"
        )
        if not path:
            return
        try:
            text = generate_zmat(self._atoms, self.current_options())
        except CfourError as exc:
            QMessageBox.warning(self, PLUGIN_NAME, str(exc))
            return
        try:
            with open(path, "w", encoding="utf-8", newline="\n") as handle:
                handle.write(text)
        except OSError as exc:
            QMessageBox.critical(self, "Error", str(exc))
            return
        self.saved_path = path
        self._saved_preview = self.preview.toPlainText()
        if not self._quiet_save:
            QMessageBox.information(self, "Success", f"File saved to {path}")

    def _saved_is_current(self):
        return (
            bool(self.saved_path)
            and os.path.isfile(self.saved_path)
            and self.preview.toPlainText() == self._saved_preview
        )

    def submit_to_cluster(self):
        """Hand the saved input to Job Manager. Saves first when needed."""
        self.follow_molecule()
        if not self._saved_is_current():
            self._quiet_save = True
            try:
                self.save_file()
            finally:
                self._quiet_save = False
            if not self._saved_is_current():
                return  # the save was cancelled or failed
        path = self.saved_path
        name = os.path.splitext(os.path.basename(path))[0]
        module = find_job_manager(self.parent())
        accepted = False
        if module is not None:
            try:
                accepted = bool(module.submit_file(path, name=name))
            except Exception:  # Job Manager refused or failed
                accepted = False
        if not accepted:
            QMessageBox.warning(
                self,
                PLUGIN_NAME,
                "Job Manager could not accept the file. Check that the plugin "
                "is installed and enabled.",
            )
            return
        self.accept()
