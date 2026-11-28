"""Metadata and host-API tests (no Qt required)."""

import cfour_input_generator as plugin


class FakeContext:
    def __init__(self):
        self.export_actions = {}
        self.menu_actions = {}
        self.windows = {}
        self.current_molecule = None

    def add_export_action(self, label, callback):
        self.export_actions[label] = callback

    def add_menu_action(self, path, callback):
        self.menu_actions[path] = callback

    def get_main_window(self):
        return None

    def get_window(self, window_id):
        return self.windows.get(window_id)

    def register_window(self, window_id, window):
        self.windows[window_id] = window


def test_plugin_metadata():
    assert plugin.PLUGIN_NAME == "CFOUR Input Generator"
    assert plugin.PLUGIN_VERSION == "0.1.0"
    assert plugin.PLUGIN_AUTHOR == "HiroYokoyama"
    assert plugin.PLUGIN_CATEGORY == "Export"
    assert plugin.PLUGIN_TAGS == ["DFT", "Generator"]
    assert plugin.PLUGIN_LICENSE == "LGPL-3.0-or-later"
    assert ">=5.0.0" in plugin.PLUGIN_SUPPORTED_MOLEDITPY_VERSION


def test_initialize_registers_export_action():
    context = FakeContext()
    plugin.initialize(context)
    assert "CFOUR Input (ZMAT)..." in context.export_actions
    assert callable(context.export_actions["CFOUR Input (ZMAT)..."])


def test_initialize_falls_back_to_menu_action():
    class OldContext:
        current_molecule = None

        def __init__(self):
            self.menu_actions = {}

        def add_menu_action(self, path, callback):
            self.menu_actions[path] = callback

        def get_main_window(self):
            return None

    context = OldContext()
    plugin.initialize(context)
    assert "Extensions/CFOUR Input Generator" in context.menu_actions


def test_atoms_from_molecule_objects_and_dicts():
    class HostAtom:
        def __init__(self, symbol, position):
            self.symbol = symbol
            self.position = position

    class HostMolecule:
        atoms = [HostAtom("O", (0.0, 0.0, 0.0)), HostAtom("H", (0.757, 0.586, 0.0))]

    atoms = plugin.atoms_from_molecule(HostMolecule())
    assert [a.symbol for a in atoms] == ["O", "H"]
    assert atoms[1].x == 0.757

    atoms = plugin.atoms_from_molecule(
        {"atoms": [{"symbol": "Cl", "x": 0.0, "y": 0.0, "z": 0.0}]}
    )
    assert [a.symbol for a in atoms] == ["Cl"]

    assert plugin.atoms_from_molecule(None) == []


class FakeRDKitAtom:
    def __init__(self, symbol, num, charge=0, radicals=0):
        self._symbol = symbol
        self._num = num
        self._charge = charge
        self._radicals = radicals

    def GetSymbol(self):
        return self._symbol

    def GetAtomicNum(self):
        return self._num

    def GetFormalCharge(self):
        return self._charge

    def GetNumRadicalElectrons(self):
        return self._radicals


class FakePos:
    def __init__(self, x, y, z):
        self.x, self.y, self.z = x, y, z


class FakeRDKitMol:
    """Duck-typed stand-in for an RDKit Mol (water / triplet O2)."""

    def __init__(self, atoms, positions):
        self._atoms = atoms
        self._positions = positions

    def GetAtoms(self):
        return self._atoms

    def GetNumAtoms(self):
        return len(self._atoms)

    def GetAtomWithIdx(self, i):
        return self._atoms[i]

    def GetConformer(self):
        mol = self

        class Conf:
            def GetAtomPosition(self, i):
                return mol._positions[i]

        return Conf()


def test_atoms_and_state_from_rdkit_like_mol():
    mol = FakeRDKitMol(
        [FakeRDKitAtom("O", 8), FakeRDKitAtom("H", 1), FakeRDKitAtom("H", 1)],
        [FakePos(0, 0, 0), FakePos(0.757, 0.586, 0), FakePos(-0.757, 0.586, 0)],
    )
    atoms = plugin.atoms_from_molecule(mol)
    assert [a.symbol for a in atoms] == ["O", "H", "H"]
    assert plugin.molecule_state(mol) == (0, 1)

    # Triplet oxygen: two radical electrons -> multiplicity 3.
    o2 = FakeRDKitMol(
        [FakeRDKitAtom("O", 8, radicals=1), FakeRDKitAtom("O", 8, radicals=1)],
        [FakePos(0, 0, 0), FakePos(0, 0, 1.208)],
    )
    assert plugin.molecule_state(o2) == (0, 3)

    # A cation: formal charge +1.
    cation = FakeRDKitMol(
        [FakeRDKitAtom("N", 7, charge=1)] + [FakeRDKitAtom("H", 1)] * 4,
        [FakePos(0, 0, 0)] * 5,
    )
    assert plugin.molecule_state(cation) == (1, 1)

    assert plugin.molecule_state(None) == (0, 1)


def test_find_job_manager():
    class Module:
        def submit_file(self, path, name=None):
            return True

    class Manager:
        plugins = [{"name": "Job Manager", "module": Module()},
                   {"name": "Other", "module": object()}]

    class MW:
        plugin_manager = Manager()

    assert plugin.find_job_manager(MW()) is not None
    assert plugin.find_job_manager(None) is None
    assert plugin.find_job_manager(object()) is None
