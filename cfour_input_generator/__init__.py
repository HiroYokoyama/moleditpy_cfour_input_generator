"""Plugin entry points and metadata for the CFOUR Input Generator plugin."""

import json
import logging
import os

PLUGIN_NAME = "CFOUR Input Generator"
PLUGIN_VERSION = "0.2.0"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = (
    "Generates input files (ZMAT) for CFOUR (Coupled-Cluster techniques "
    "for Computational Chemistry) calculations: HF, MP2 and coupled-cluster "
    "single points, geometry optimizations and harmonic frequencies from "
    "the current molecule in Cartesian coordinates."
)
PLUGIN_CATEGORY = "Export"
PLUGIN_TAGS = ["DFT", "Generator"]
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_SUPPORTED_PYTHON_VERSION = ">=3.9"
PLUGIN_DEPENDENCIES = ["PySide6-Essentials"]
PLUGIN_LICENSE = "LGPL-3.0-or-later"

SETTINGS_FILE = os.path.join(os.path.dirname(__file__), "settings.json")
WINDOW_ID = "cfour_input_generator_dialog"
JOB_MANAGER_PLUGIN_NAME = "Job Manager"

_context = None  # Stored from initialize() so run() can use the registry API


def find_job_manager(main_window):
    """The Job Manager module when installed and offering submit_file, else None.

    Plugins cannot import each other by name, so Job Manager is found in
    the host's plugin list and recognized by its public ``submit_file``
    entry point (the pattern used by the other input generators).
    """
    manager = getattr(main_window, "plugin_manager", None)
    for record in getattr(manager, "plugins", None) or []:
        try:
            if record.get("name") != JOB_MANAGER_PLUGIN_NAME:
                continue
            module = record.get("module")
        except AttributeError:
            continue
        if module is not None and callable(getattr(module, "submit_file", None)):
            return module
    return None


# ----------------------------------------------------------------------
# Molecule extraction
# ----------------------------------------------------------------------

def _is_ghost(atom):
    """True for the XYZ Editor's ghost labels: ``H:``, ``H-Bq``, ``Bq``."""
    if not (hasattr(atom, "HasProp") and atom.HasProp("custom_symbol")):
        return False
    label = atom.GetProp("custom_symbol").strip().upper()
    return label == "BQ" or label.endswith((":", "-BQ"))


def _atoms_from_rdkit(mol):
    from .generator import Atom

    conformer = mol.GetConformer()
    atoms = []
    for i in range(mol.GetNumAtoms()):
        atom = mol.GetAtomWithIdx(i)
        if _is_ghost(atom):
            raise ValueError(
                "it has ghost atoms, which this plugin cannot write. "
                "Remove them in the XYZ Editor"
            )
        pos = conformer.GetAtomPosition(i)
        atoms.append(Atom(atom.GetSymbol(), float(pos.x), float(pos.y), float(pos.z)))
    return atoms


def _atom_from_obj(obj):
    """Convert one host atom object/dict into a generator Atom, or None."""
    from .generator import Atom

    if isinstance(obj, dict):
        symbol = obj.get("symbol") or obj.get("element")
        pos = obj.get("position") or obj.get("coords") or obj.get("coordinate")
        if pos is None and {"x", "y", "z"} <= set(obj):
            pos = (obj["x"], obj["y"], obj["z"])
    else:
        symbol = getattr(obj, "symbol", None) or getattr(obj, "element", None)
        pos = (
            getattr(obj, "position", None)
            or getattr(obj, "coords", None)
            or getattr(obj, "coordinate", None)
        )
        if pos is None and all(hasattr(obj, axis) for axis in ("x", "y", "z")):
            pos = (obj.x, obj.y, obj.z)
    if symbol is None or pos is None:
        return None
    try:
        return Atom(str(symbol), float(pos[0]), float(pos[1]), float(pos[2]))
    except (TypeError, ValueError, IndexError):
        return None


def atoms_from_molecule(molecule):
    """Extract generator Atoms from a host molecule object, [] if it cannot be read."""
    return read_atoms(molecule)[0]


def read_atoms(molecule):
    """Return (atoms, problem) of a host molecule; problem says why it has none.

    Handles RDKit molecules (``mw.current_mol`` / the usual
    ``context.current_molecule``) as well as simple objects/dicts with
    an ``atoms`` sequence.
    """
    if molecule is None:
        return [], "No molecule is loaded"
    if hasattr(molecule, "GetAtoms") and hasattr(molecule, "GetConformer"):
        count = getattr(molecule, "GetNumConformers", None)
        if count is not None and count() == 0:
            return [], "The molecule has no 3D structure"
        try:
            return _atoms_from_rdkit(molecule), ""
        except Exception as exc:  # dummy atom, etc.
            logging.warning("%s: could not read RDKit molecule: %s", PLUGIN_NAME, exc)
            return [], f"The molecule cannot be used: {exc}"
    raw_atoms = getattr(molecule, "atoms", None)
    if raw_atoms is None and isinstance(molecule, dict):
        raw_atoms = molecule.get("atoms")
    atoms = [_atom_from_obj(obj) for obj in raw_atoms or ()]
    if None in atoms:
        return [], "The molecule has an atom that cannot be read"
    return atoms, "" if atoms else "The molecule has no atoms"


def molecule_state(molecule):
    """Initial (charge, multiplicity) derived from an RDKit molecule.

    Follows the other input generators: the charge is the formal
    charge, and the multiplicity comes from explicit radical electrons,
    with electron parity settling what they leave open.  Returns
    (0, 1) when the molecule is not an RDKit mol or cannot be read.
    """
    if molecule is None or not hasattr(molecule, "GetAtoms"):
        return 0, 1
    try:
        charge = 0
        total_electrons = 0
        unpaired = 0
        for atom in molecule.GetAtoms():
            charge += atom.GetFormalCharge()
            total_electrons += atom.GetAtomicNum()
            unpaired += atom.GetNumRadicalElectrons()
        total_electrons -= charge
        if (total_electrons - unpaired) % 2 != 0:
            unpaired = unpaired + 1 if unpaired == 0 else unpaired - 1
        return charge, unpaired + 1
    except Exception as exc:
        logging.warning("%s: could not derive charge/multiplicity: %s", PLUGIN_NAME, exc)
        return 0, 1


def _get_molecule(mw):
    """Current molecule: context first, then the main window (CP2K pattern)."""
    if _context is not None:
        try:
            molecule = _context.current_molecule
        except Exception as exc:  # host API guard
            logging.warning("%s: could not read the molecule: %s", PLUGIN_NAME, exc)
            molecule = None
        if molecule is not None:
            return molecule
    return getattr(mw, "current_mol", None)


def _charge_signature(molecule):
    """What the charge and multiplicity of the molecule are derived from."""
    if molecule is None or not hasattr(molecule, "GetAtoms"):
        return None
    return tuple(
        (a.GetAtomicNum(), a.GetFormalCharge(), a.GetNumRadicalElectrons())
        for a in molecule.GetAtoms()
    )


def _read_editor(mw):
    """Atoms, problem, (charge, multiplicity) and signature of the editor's molecule."""
    molecule = _get_molecule(mw)
    atoms, problem = read_atoms(molecule)
    return atoms, problem, molecule_state(molecule), _charge_signature(molecule)


# ----------------------------------------------------------------------
# Settings persistence (settings.json next to the package, CP2K style)
# ----------------------------------------------------------------------

def _load_settings():
    try:
        with open(SETTINGS_FILE, encoding="utf-8") as handle:
            data = json.load(handle)
        return data if isinstance(data, dict) else {}
    except (OSError, ValueError):
        return {}


def _save_settings(settings):
    try:
        with open(SETTINGS_FILE, "w", encoding="utf-8") as handle:
            json.dump(settings, handle, indent=2)
    except OSError as exc:
        logging.warning("%s: could not save settings: %s", PLUGIN_NAME, exc)


current_settings = _load_settings()


# ----------------------------------------------------------------------
# Entry points
# ----------------------------------------------------------------------

def _open_dialog(mw):
    if _context is not None:
        try:
            mw = _context.get_main_window()
        except Exception:  # host API guard
            pass
        existing = None
        try:
            existing = _context.get_window(WINDOW_ID)
        except Exception:  # host API guard
            existing = None
        if existing is not None and existing.isVisible():
            # Raising an active window is no event that would make it look.
            existing.follow_molecule()
            existing.raise_()
            existing.activateWindow()
            return existing

    from .dialog import CfourInputDialog

    dialog = CfourInputDialog(
        parent=mw,
        settings=current_settings,
        read_editor=lambda: _read_editor(mw),
    )

    def _persist():
        current_settings.update(dialog.collect_settings())
        _save_settings(current_settings)

    dialog.finished.connect(_persist)
    if _context is not None:
        try:
            _context.register_window(WINDOW_ID, dialog)
        except Exception:  # host API guard
            pass
    dialog.show()
    return dialog


def run(main_window):
    """Entry point for the host's automatic Plugins-menu item.

    Safe alongside the entry registered in initialize(): that one goes
    to the Export menu, while a module exposing ``run`` is listed under
    Plugins, so the two do not collide.
    """
    return _open_dialog(main_window)


def initialize(context):
    """Initialize the plugin: register the Export-menu entry."""
    global _context
    _context = context

    def show_dialog():
        _open_dialog(context.get_main_window())

    add_export_action = getattr(context, "add_export_action", None)
    if callable(add_export_action):
        add_export_action("CFOUR Input (ZMAT)...", show_dialog)
    else:  # older hosts without an Export menu API
        context.add_menu_action("Extensions/CFOUR Input Generator", show_dialog)
