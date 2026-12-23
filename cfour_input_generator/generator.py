"""Pure-Python CFOUR ``ZMAT`` file generator (no Qt dependencies).

The generator writes the documented Cartesian form of a CFOUR input
file (``ZMAT``):

* line 1: title
* one line per atom: element symbol and Cartesian coordinates in free
  format (keyword ``COORD=CARTESIAN``)
* the keyword section, introduced by ``*CFOUR(`` and closed by ``)``

There is no variables/constants section: Cartesian input uses no
Z-matrix variables, so that section is empty and is omitted.

Only keyword spellings verified against the official CFOUR
documentation (https://cfour.uni-mainz.de/cfour/) are emitted; see
``design.md`` for the verified keyword table and the list of excluded
items.

Cartesian caveat: the CFOUR documentation ("Use Of Cartesian
Coordinates") states that with Cartesian input "only single-point
calculations can be performed", and geometry optimizations are
documented as being triggered by ``*``-marked variables of an
internal-coordinate Z-matrix.  The optimization and frequency keywords
themselves (``GEO_METHOD``/``GEO_CONV``/…, ``VIBRATION``/``VIB``,
``FD_*``) are documented in the official keyword list, so this
generator emits them for ``opt``/``freq`` jobs — but
:func:`job_warnings` reports the documented Cartesian caveat for
those jobs, and the plugin dialog displays it.  The geometry section
has to be replaced by a Z-matrix before such a job is run.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

__all__ = [
    "Atom",
    "BASES",
    "CARTESIAN_JOB_WARNINGS",
    "CfourError",
    "CfourOptions",
    "CfourRestrictionError",
    "FREQ_MODES",
    "GEO_METHODS",
    "METHODS",
    "PROPS",
    "REFERENCES",
    "build_keywords",
    "generate_zmat",
    "job_warnings",
]


class CfourError(ValueError):
    """Raised for invalid generator input."""


class CfourRestrictionError(CfourError):
    """Deprecated: kept for API compatibility.

    Earlier versions raised this for opt/freq jobs; those jobs are now
    generated (with the documented Cartesian caveat reported by
    :func:`job_warnings`).
    """


#: Calculation levels (``CALC``), following the official "Quantum
#: Chemical Method Input" page and the ``CALC_LEVEL`` entry of the
#: official keyword list.  Hartree-Fock is emitted as ``CALC=SCF``
#: (the spelling used in the official examples; the method page lists
#: HF as an alternative).  Levels that the method page marks as "not
#: part of the public release" or as only available through the MRCC
#: interface (CCSDTQ and beyond, FCI, CC(n), CI(n), CASSCF, ...) are
#: excluded; see design.md.
METHODS = {
    "HF": "SCF",
    "MP2": "MP2",
    "MP3": "MP3",
    "SDQ-MP4": "SDQ-MP4",
    "MP4": "MP4",
    "CCD": "CCD",
    "CCSD": "CCSD",
    "CCSD(T)": "CCSD(T)",
    "CCSD[T]": "CCSD[T]",
    "CCSDT": "CCSDT",
    "CCSDT-1": "CCSDT-1",
    "CCSDT-1b": "CCSDT-1b",
    "CCSDT-2": "CCSDT-2",
    "CCSDT-3": "CCSDT-3",
    "CCSDT-4": "CCSDT-4",
    "CC2": "CC2",
    "CC3": "CC3",
    "QCISD": "QCISD",
    "QCISD(T)": "QCISD(T)",
    "CID": "CID",
    "CISD": "CISD",
    "LCCD": "LCCD",
    "LCCSD": "LCCSD",
    "UCC(4)": "UCC(4)",
}

#: Methods with a correlation treatment (FROZEN_CORE, ABCDTYPE,
#: LINEQ_CONV may apply).
_CORRELATED = set(METHODS) - {"HF"}

#: Methods solving CC amplitude equations (CC_CONV, CC_MAXCYC and
#: CC_PROGRAM apply).
_CC_METHODS = {
    "CCD", "CCSD", "CCSD(T)", "CCSD[T]", "CCSDT", "CCSDT-1",
    "CCSDT-1b", "CCSDT-2", "CCSDT-3", "CCSDT-4", "CC2", "CC3",
    "QCISD", "QCISD(T)", "CID", "CISD", "LCCD", "LCCSD", "UCC(4)",
}

#: Predefined basis sets (``BASIS``), taken from the ``BASIS`` entry
#: of the official keyword list (which enumerates the standard sets
#: known to CFOUR) and the "Basis-Set Input" page.  The Karlsruhe
#: lower-case labels are omitted because the two official pages spell
#: them inconsistently (see design.md).
BASES = [
    "STO-3G", "3-21G", "4-31G", "6-31G", "6-31G*", "6-31G**",
    "6-311G", "6-311G*", "6-311G**",
    "DZ", "DZP", "TZ", "TZP", "TZ2P",
    "PVDZ", "PVTZ", "PVQZ", "PV5Z", "PV6Z",
    "PCVDZ", "PCVTZ", "PCVQZ", "PCV5Z", "PCV6Z",
    "AUG-PVDZ", "AUG-PVTZ", "AUG-PVQZ", "AUG-PV5Z", "AUG-PV6Z",
    "D-AUG-PVDZ", "D-AUG-PVTZ", "D-AUG-PVQZ",
    "cc-pVDZ", "cc-pVTZ", "cc-pVQZ", "cc-pV5Z", "cc-pV6Z",
    "cc-pCVDZ", "cc-pCVTZ", "cc-pCVQZ",
    "WMR", "ANO0", "ANO1", "ANO2", "ANO-RCC",
]

#: Values of the ``REFERENCE`` keyword (keyword list: RHF is the
#: default; UHF/ROHF for open shells).
REFERENCES = ["RHF", "UHF", "ROHF"]

#: Values of the ``PROPS`` keyword offered here (keyword list:
#: FIRST_ORDER = one-electron properties such as dipole and quadrupole
#: moments; SECOND_ORDER = static polarizabilities; NMR = NMR chemical
#: shifts/shieldings with GIAOs by default).
PROPS = ["FIRST_ORDER", "SECOND_ORDER", "NMR"]

#: Values of ``GEO_METHOD`` for optimization jobs (keyword list;
#: SINGLE_POINT is omitted because it is the single-point job itself).
GEO_METHODS = ["NR", "RFA", "TS", "MANR", "ENERONLY", "STEEPDESCENT"]

#: Values of ``VIB`` for frequency jobs (keyword list ``VIBRATION``:
#: ANALYTIC and FINDIF; the harmonic-frequencies page instructs to use
#: EXACT in the current release instead of ANALYTIC).
FREQ_MODES = ["ANALYTIC", "EXACT", "FINDIF"]

#: Finite-difference algorithms (``FD_CALCTYPE``, keyword list).
FD_CALCTYPES = ["GRADONLY", "ENERONLY", "MIXED"]

#: Values of ``CC_PROGRAM`` in the public release (keyword list).
CC_PROGRAMS = ["VCC", "ECC", "NCC"]

#: Values of ``ABCDTYPE`` (keyword list).
ABCDTYPES = ["STANDARD", "AOBASIS"]

#: Values of ``MEM_UNIT`` (keyword list).
MEM_UNITS = ["INTEGERWORDS", "kB", "MB", "GB", "TB"]

_UNITS = ["ANGSTROM", "BOHR"]

#: What the documentation says about opt/freq jobs with Cartesian input.
CARTESIAN_JOB_WARNINGS = {
    "opt": (
        "CFOUR cannot optimize a geometry with this input: optimizations need "
        "a Z-matrix with *-marked variables, and Cartesian coordinates "
        "(COORD=CARTESIAN) are for single-point calculations. Replace the "
        "geometry section by a Z-matrix before running the job."
    ),
    "freq": (
        "The CFOUR manual allows only single-point calculations with Cartesian "
        "coordinates (COORD=CARTESIAN), so this frequency job may not run. "
        "Replace the geometry section by a Z-matrix to be sure."
    ),
}

#: Element symbols in the order of their atomic numbers.
_ELEMENTS = (
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U", "Np", "Pu",
)


def _normalize_symbol(symbol):
    """Return the standard-case element symbol or raise CfourError."""
    if not isinstance(symbol, str):
        raise CfourError(f"Element symbol must be a string, got {symbol!r}")
    sym = symbol.strip()
    normalized = sym[:1].upper() + sym[1:].lower() if sym else ""
    if normalized not in _ELEMENTS:
        raise CfourError(f"Unknown element symbol: {symbol!r}")
    return normalized


@dataclass
class Atom:
    """One atom in Cartesian coordinates (Angstrom unless stated)."""

    symbol: str
    x: float
    y: float
    z: float

    def __post_init__(self):
        self.symbol = _normalize_symbol(self.symbol)
        for name in ("x", "y", "z"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise CfourError(f"Coordinate {name} of {self.symbol} is not a number: {value!r}")
            if not math.isfinite(value):
                raise CfourError(f"Coordinate {name} of {self.symbol} is not finite: {value!r}")
            setattr(self, name, float(value))


@dataclass
class CfourOptions:
    """Options controlling the generated ZMAT file."""

    title: str = "CFOUR calculation"
    method: str = "HF"
    basis: str = "PVDZ"
    job: str = "sp"
    charge: int = 0
    multiplicity: int = 1
    reference: str | None = None
    props: str | None = None
    frozen_core: bool = False
    symmetry: bool = True
    spherical: bool = True
    abcdtype: str | None = None
    cc_program: str | None = None
    memory_size: int | None = None
    memory_unit: str = "MB"
    scf_conv: int | None = None
    scf_maxcyc: int | None = None
    cc_conv: int | None = None
    cc_maxcyc: int | None = None
    lineq_conv: int | None = None
    # Geometry optimization (job="opt")
    geo_method: str = "NR"
    geo_conv: int | None = None
    geo_maxcyc: int | None = None
    geo_maxstep: int | None = None
    # Harmonic frequencies (job="freq")
    freq_mode: str = "FINDIF"
    fd_calctype: str | None = None
    fd_stepsize: int | None = None
    fd_project: bool | None = None
    units: str = "ANGSTROM"
    extra_keywords: dict = field(default_factory=dict)


def _validate_conv(name, value):
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int) or not 1 <= value <= 15:
        raise CfourError(f"{name} must be an integer between 1 and 15 (threshold 10^-N), got {value!r}")
    return value


def _validate_positive_int(name, value, maximum=100000):
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int) or not 1 <= value <= maximum:
        raise CfourError(f"{name} must be an integer between 1 and {maximum}, got {value!r}")
    return value


def _normalize_job(job):
    job = str(job).lower()
    if job in ("opt", "optimization", "geo_opt", "geometry_optimization"):
        return "opt"
    if job in ("freq", "frequency", "frequencies", "vib"):
        return "freq"
    if job == "sp":
        return "sp"
    raise CfourError(f"Unknown job type {job!r}; supported: 'sp', 'opt', 'freq'")


def job_warnings(options):
    """Remarks on the requested job that do not stop it (see design.md)."""
    warnings = []
    job = _normalize_job(options.job)
    if job in CARTESIAN_JOB_WARNINGS:
        warnings.append(CARTESIAN_JOB_WARNINGS[job])
    if options.basis not in BASES:
        warnings.append(
            f"The basis set {options.basis} is not in the list of this plugin. "
            "It must have this name in the GENBAS file of the job."
        )
    return warnings


def build_keywords(options):
    """Return the ordered ``KEY=VALUE`` list for the *CFOUR section."""
    if options.method not in METHODS:
        raise CfourError(
            f"Unknown method {options.method!r}; supported: {', '.join(METHODS)}"
        )
    if not re.fullmatch(r"[A-Za-z0-9*+_.-]+", str(options.basis)):
        raise CfourError(
            f"Unknown basis {options.basis!r}: a basis set is one word of "
            "letters, digits and * + - _ ."
        )
    if isinstance(options.charge, bool) or not isinstance(options.charge, int):
        raise CfourError(f"Charge must be an integer, got {options.charge!r}")
    if (
        isinstance(options.multiplicity, bool)
        or not isinstance(options.multiplicity, int)
        or options.multiplicity < 1
    ):
        raise CfourError(f"Multiplicity must be a positive integer, got {options.multiplicity!r}")
    units = str(options.units).upper()
    if units not in _UNITS:
        raise CfourError(f"Units must be one of {_UNITS}, got {options.units!r}")
    job = _normalize_job(options.job)
    correlated = options.method in _CORRELATED
    cc_method = options.method in _CC_METHODS

    reference = options.reference
    if reference is not None:
        reference = str(reference).upper()
        if reference not in REFERENCES:
            raise CfourError(f"Reference must be one of {REFERENCES}, got {options.reference!r}")
        if reference == "RHF" and options.multiplicity > 1:
            raise CfourError(
                "REFERENCE=RHF is for closed shells. Choose UHF or ROHF for "
                f"multiplicity {options.multiplicity}"
            )
    elif options.multiplicity > 1:
        # Open-shell default: unrestricted Hartree-Fock reference.
        reference = "UHF"

    props = options.props
    if props is not None:
        props = str(props).upper()
        if props not in PROPS:
            raise CfourError(f"Props must be one of {PROPS}, got {options.props!r}")

    if options.frozen_core and not correlated:
        raise CfourError("FROZEN_CORE only applies to correlated methods (not HF)")

    abcdtype = options.abcdtype
    if abcdtype is not None:
        abcdtype = str(abcdtype).upper()
        if abcdtype not in ABCDTYPES:
            raise CfourError(f"ABCDTYPE must be one of {ABCDTYPES}, got {options.abcdtype!r}")
        if not correlated:
            raise CfourError("ABCDTYPE only applies to post-HF (correlated) methods")

    cc_program = options.cc_program
    if cc_program is not None:
        cc_program = str(cc_program).upper()
        if cc_program not in CC_PROGRAMS:
            raise CfourError(f"CC_PROGRAM must be one of {CC_PROGRAMS}, got {options.cc_program!r}")
        if not cc_method:
            raise CfourError("CC_PROGRAM only applies to coupled-cluster methods")

    memory_size = _validate_positive_int("MEMORY_SIZE", options.memory_size, maximum=10**12)
    memory_unit = str(options.memory_unit)
    if memory_unit not in MEM_UNITS:
        raise CfourError(f"MEM_UNIT must be one of {MEM_UNITS}, got {options.memory_unit!r}")

    scf_conv = _validate_conv("SCF_CONV", options.scf_conv)
    scf_maxcyc = _validate_positive_int("SCF_MAXCYC", options.scf_maxcyc)
    cc_conv = _validate_conv("CC_CONV", options.cc_conv)
    if cc_conv is not None and not cc_method:
        raise CfourError("CC_CONV only applies to coupled-cluster methods")
    cc_maxcyc = _validate_positive_int("CC_MAXCYC", options.cc_maxcyc)
    if cc_maxcyc is not None and not cc_method:
        raise CfourError("CC_MAXCYC only applies to coupled-cluster methods")
    lineq_conv = _validate_conv("LINEQ_CONV", options.lineq_conv)
    if lineq_conv is not None and not correlated:
        raise CfourError("LINEQ_CONV only applies to correlated methods (not HF)")

    keywords = [
        f"CALC={METHODS[options.method]}",
        f"BASIS={options.basis}",
        "COORD=CARTESIAN",
        f"UNITS={units}",
    ]
    if options.charge != 0:
        keywords.append(f"CHARGE={options.charge}")
    if options.multiplicity != 1:
        keywords.append(f"MULTIPLICITY={options.multiplicity}")
    if reference is not None:
        keywords.append(f"REFERENCE={reference}")
    if props is not None:
        keywords.append(f"PROPS={props}")
    if options.frozen_core:
        keywords.append("FROZEN_CORE=ON")
    if not options.symmetry:
        keywords.append("SYMMETRY=OFF")
    if not options.spherical:
        keywords.append("SPHERICAL=OFF")
    if abcdtype is not None:
        keywords.append(f"ABCDTYPE={abcdtype}")
    if cc_program is not None:
        keywords.append(f"CC_PROGRAM={cc_program}")
    if memory_size is not None:
        keywords.append(f"MEMORY_SIZE={memory_size}")
        keywords.append(f"MEM_UNIT={memory_unit}")
    if scf_conv is not None:
        keywords.append(f"SCF_CONV={scf_conv}")
    if scf_maxcyc is not None:
        keywords.append(f"SCF_MAXCYC={scf_maxcyc}")
    if cc_conv is not None:
        keywords.append(f"CC_CONV={cc_conv}")
    if cc_maxcyc is not None:
        keywords.append(f"CC_MAXCYC={cc_maxcyc}")
    if lineq_conv is not None:
        keywords.append(f"LINEQ_CONV={lineq_conv}")

    if job == "opt":
        keywords.extend(_opt_keywords(options))
    elif job == "freq":
        keywords.extend(_freq_keywords(options))

    for key, value in options.extra_keywords.items():
        key = str(key).strip().upper()
        if not key or not all(c.isalnum() or c == "_" for c in key):
            raise CfourError(f"Invalid extra keyword name: {key!r}")
        if key in {kw.split("=", 1)[0] for kw in keywords}:
            raise CfourError(f"Extra keyword duplicates a standard keyword: {key}")
        keywords.append(f"{key}={value}")
    return keywords


def _opt_keywords(options):
    geo_method = str(options.geo_method).upper()
    if geo_method not in GEO_METHODS:
        raise CfourError(f"GEO_METHOD must be one of {GEO_METHODS}, got {options.geo_method!r}")
    keywords = [f"GEO_METHOD={geo_method}"]
    geo_conv = _validate_conv("GEO_CONV", options.geo_conv)
    if geo_conv is not None:
        keywords.append(f"GEO_CONV={geo_conv}")
    geo_maxcyc = _validate_positive_int("GEO_MAXCYC", options.geo_maxcyc)
    if geo_maxcyc is not None:
        keywords.append(f"GEO_MAXCYC={geo_maxcyc}")
    geo_maxstep = _validate_positive_int("GEO_MAXSTEP", options.geo_maxstep)
    if geo_maxstep is not None:
        keywords.append(f"GEO_MAXSTEP={geo_maxstep}")
    return keywords


def _freq_keywords(options):
    freq_mode = str(options.freq_mode).upper()
    if freq_mode not in FREQ_MODES:
        raise CfourError(f"VIB must be one of {FREQ_MODES}, got {options.freq_mode!r}")
    keywords = [f"VIB={freq_mode}"]
    if options.fd_calctype is not None or options.fd_stepsize is not None or options.fd_project is not None:
        if freq_mode != "FINDIF":
            raise CfourError("FD_* keywords only apply to VIB=FINDIF frequency calculations")
    if options.fd_calctype is not None:
        fd_calctype = str(options.fd_calctype).upper()
        if fd_calctype not in FD_CALCTYPES:
            raise CfourError(f"FD_CALCTYPE must be one of {FD_CALCTYPES}, got {options.fd_calctype!r}")
        keywords.append(f"FD_CALCTYPE={fd_calctype}")
    fd_stepsize = _validate_positive_int("FD_STEPSIZE", options.fd_stepsize, maximum=1000)
    if fd_stepsize is not None:
        keywords.append(f"FD_STEPSIZE={fd_stepsize}")
    if options.fd_project is not None:
        keywords.append(f"FD_PROJECT={'ON' if options.fd_project else 'OFF'}")
    return keywords


def _format_keyword_section(keywords, width=78):
    """Format the *CFOUR(...) section, wrapping long lines as in the
    CFOUR examples (continuation lines start with a single space)."""
    body = ",".join(keywords)
    single = f"*CFOUR({body})"
    if len(single) <= width:
        return single
    lines = []
    current = "*CFOUR("
    for kw in keywords:
        piece = kw if current in ("*CFOUR(", " ") else "," + kw
        if len(current) + len(piece) > width and current not in ("*CFOUR(", " "):
            lines.append(current)
            current = " " + kw
        else:
            current += piece
    lines.append(current + ")")
    return "\n".join(lines)


def _check_electron_count(atoms, options):
    """Refuse a multiplicity that the electrons cannot have."""
    electrons = sum(_ELEMENTS.index(a.symbol) + 1 for a in atoms) - options.charge
    unpaired = options.multiplicity - 1
    if electrons < 0 or unpaired > electrons or (electrons - unpaired) % 2:
        raise CfourError(
            f"Multiplicity {options.multiplicity} is not possible with "
            f"{electrons} electrons (charge {options.charge})"
        )


def generate_zmat(atoms, options=None):
    """Generate the full text of a CFOUR ``ZMAT`` file.

    ``atoms`` is a sequence of :class:`Atom` (or dicts / tuples that can
    be converted).  Jobs: ``sp`` (single point), ``opt`` (geometry
    optimization via GEO_* keywords) and ``freq`` (harmonic frequencies
    via VIB/FD_* keywords).  For ``opt``/``freq`` see the documented
    Cartesian caveat reported by :func:`job_warnings`.
    """
    if options is None:
        options = CfourOptions()
    _normalize_job(options.job)  # validate early

    atoms = [_coerce_atom(a) for a in atoms]
    if not atoms:
        raise CfourError("At least one atom is required")

    keywords = build_keywords(options)
    _check_electron_count(atoms, options)

    title = " ".join(str(options.title).splitlines()).strip()
    if not title:
        title = "CFOUR calculation"

    lines = [title]
    for atom in atoms:
        lines.append(f"{atom.symbol} {atom.x:.8f} {atom.y:.8f} {atom.z:.8f}")
    # CFOUR reads atoms until a blank line; without it the keyword section
    # would be read as one more atom.  The file also ends with a blank line.
    lines.append("")
    lines.append(_format_keyword_section(keywords))
    lines.append("")
    return "\n".join(lines) + "\n"


def _coerce_atom(obj):
    if isinstance(obj, Atom):
        return obj
    if isinstance(obj, dict):
        try:
            return Atom(obj["symbol"], obj["x"], obj["y"], obj["z"])
        except KeyError as exc:
            raise CfourError(f"Atom dict is missing key {exc}") from exc
    if isinstance(obj, (tuple, list)) and len(obj) == 4:
        return Atom(obj[0], obj[1], obj[2], obj[3])
    raise CfourError(f"Cannot interpret atom specification: {obj!r}")
