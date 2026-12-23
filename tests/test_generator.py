"""Golden and validation tests for the pure-Python CFOUR generator."""

import itertools
import math

import pytest

from cfour_input_generator.generator import (
    Atom,
    CfourError,
    CfourOptions,
    build_keywords,
    generate_zmat,
    job_warnings,
)
from cfour_input_generator.zmatrix import zmatrix

WATER = [
    Atom("O", 0.0, 0.0, 0.0),
    Atom("H", 0.757, 0.586, 0.0),
    Atom("H", -0.757, 0.586, 0.0),
]


def test_golden_single_point_hf_sto3g():
    text = generate_zmat(WATER, CfourOptions(title="Water HF/STO-3G", method="HF", basis="STO-3G"))
    assert text == (
        "Water HF/STO-3G\n"
        "O 0.00000000 0.00000000 0.00000000\n"
        "H 0.75700000 0.58600000 0.00000000\n"
        "H -0.75700000 0.58600000 0.00000000\n"
        "\n"
        "*CFOUR(CALC=SCF,BASIS=STO-3G,COORD=CARTESIAN,UNITS=ANGSTROM)\n"
        "\n"
    )


def test_golden_ccsdt_charged_with_convergence():
    text = generate_zmat(
        WATER,
        CfourOptions(
            title="Water CCSD(T)/cc-pVTZ",
            method="CCSD(T)",
            basis="cc-pVTZ",
            charge=-2,
            scf_conv=10,
            cc_conv=9,
        ),
    )
    assert text == (
        "Water CCSD(T)/cc-pVTZ\n"
        "O 0.00000000 0.00000000 0.00000000\n"
        "H 0.75700000 0.58600000 0.00000000\n"
        "H -0.75700000 0.58600000 0.00000000\n"
        "\n"
        "*CFOUR(CALC=CCSD(T),BASIS=cc-pVTZ,COORD=CARTESIAN,UNITS=ANGSTROM,CHARGE=-2\n"
        " SCF_CONV=10,CC_CONV=9)\n"
        "\n"
    )


@pytest.mark.parametrize("job", ["sp", "opt", "freq"])
@pytest.mark.parametrize("atoms", [WATER[:1], WATER])
def test_blank_line_ends_the_atom_list(job, atoms):
    # CFOUR reads atoms until the first blank line, so the keyword section
    # must come after one, for every job and any number of atoms.
    if job != "sp" and len(atoms) == 1:
        pytest.skip("one atom has no internal coordinates")
    lines = generate_zmat(atoms, CfourOptions(job=job)).split("\n")
    end = lines.index("")
    assert len(lines[1:end]) == len(atoms)
    assert not any("*CFOUR" in line for line in lines[:end])
    if job != "sp":  # the variables have their own block
        end = lines.index("", end + 1)
    assert lines[end + 1].startswith("*CFOUR(")
    # The keyword section is one block and a blank line ends the file.
    assert "" not in lines[end + 1:-2]
    assert lines[-3].endswith(")")
    assert lines[-2:] == ["", ""]


def test_open_shell_defaults_to_uhf():
    keywords = build_keywords(CfourOptions(method="MP2", basis="PVDZ", multiplicity=2))
    assert "CALC=MP2" in keywords
    assert "MULTIPLICITY=2" in keywords
    assert "REFERENCE=UHF" in keywords


def test_open_shell_rohf_explicit():
    keywords = build_keywords(
        CfourOptions(method="CCSD", basis="DZ", multiplicity=3, reference="ROHF")
    )
    assert "REFERENCE=ROHF" in keywords
    assert "MULTIPLICITY=3" in keywords


def test_closed_shell_emits_no_charge_mult_reference():
    keywords = build_keywords(CfourOptions())
    assert not any(k.startswith("CHARGE=") for k in keywords)
    assert not any(k.startswith("MULTIPLICITY=") for k in keywords)
    assert not any(k.startswith("REFERENCE=") for k in keywords)


def test_units_bohr():
    keywords = build_keywords(CfourOptions(units="BOHR"))
    assert "UNITS=BOHR" in keywords
    assert "COORD=CARTESIAN" in keywords


def test_keyword_section_wraps_and_closes():
    text = generate_zmat(
        WATER,
        CfourOptions(
            method="CCSD(T)",
            basis="AUG-PVTZ",
            charge=-2,
            multiplicity=3,
            reference="ROHF",
            scf_conv=12,
            cc_conv=11,
        ),
    )
    section = text.splitlines()[-3:-1]
    joined = "".join(line.strip() for line in section)
    assert joined.startswith("*CFOUR(")
    assert joined.endswith(")")
    for token in (
        "CALC=CCSD(T)",
        "BASIS=AUG-PVTZ",
        "CHARGE=-2",
        "MULTIPLICITY=3",
        "REFERENCE=ROHF",
        "SCF_CONV=12",
        "CC_CONV=11",
    ):
        assert token in joined


def test_title_is_single_line():
    text = generate_zmat(WATER, CfourOptions(title="first\nsecond"))
    assert text.splitlines()[0] == "first second"


def test_atom_input_forms_and_symbol_normalization():
    text = generate_zmat(
        [("CL", 0, 0, 0), {"symbol": "h", "x": 0.0, "y": 0.0, "z": 1.2745244}],
        CfourOptions(title="HCl", method="CCSD", basis="DZP"),
    )
    lines = text.splitlines()
    assert lines[1].startswith("Cl ")
    assert lines[2].startswith("H ")


def test_optimization_keywords():
    keywords = build_keywords(CfourOptions(job="opt", geo_method="TS", geo_conv=6,
                                           geo_maxcyc=100, geo_maxstep=200))
    assert "GEO_METHOD=TS" in keywords
    assert "GEO_CONV=6" in keywords
    assert "GEO_MAXCYC=100" in keywords
    assert "GEO_MAXSTEP=200" in keywords
    # Default optimization method is NR.
    assert "GEO_METHOD=NR" in build_keywords(CfourOptions(job="opt"))
    with pytest.raises(CfourError, match="GEO_METHOD"):
        build_keywords(CfourOptions(job="opt", geo_method="BFGS"))


def test_frequency_keywords():
    keywords = build_keywords(CfourOptions(job="freq"))
    assert "VIB=FINDIF" in keywords  # default mode
    assert "VIB=ANALYTIC" in build_keywords(CfourOptions(job="freq", freq_mode="ANALYTIC"))
    assert "VIB=EXACT" in build_keywords(CfourOptions(job="freq", freq_mode="EXACT"))
    keywords = build_keywords(CfourOptions(
        job="freq", freq_mode="FINDIF", fd_calctype="GRADONLY",
        fd_stepsize=10, fd_project=False,
    ))
    assert "FD_CALCTYPE=GRADONLY" in keywords
    assert "FD_STEPSIZE=10" in keywords
    assert "FD_PROJECT=OFF" in keywords
    with pytest.raises(CfourError, match="FD_"):
        build_keywords(CfourOptions(job="freq", freq_mode="ANALYTIC", fd_stepsize=5))


def test_opt_freq_say_that_a_zmatrix_is_written():
    assert job_warnings(CfourOptions(job="sp")) == []
    for job in ("opt", "freq"):
        warnings = job_warnings(CfourOptions(job=job))
        assert len(warnings) == 1
        assert "Z-matrix" in warnings[0]


def test_unknown_job_rejected():
    with pytest.raises(CfourError, match="Unknown job"):
        generate_zmat(WATER, CfourOptions(job="ts"))


def test_empty_molecule_rejected():
    with pytest.raises(CfourError, match="At least one atom"):
        generate_zmat([], CfourOptions())


def test_unknown_element_rejected():
    with pytest.raises(CfourError, match="Unknown element"):
        Atom("Xx", 0.0, 0.0, 0.0)


def test_nonfinite_coordinate_rejected():
    with pytest.raises(CfourError, match="not finite"):
        Atom("H", float("inf"), 0.0, 0.0)


def test_unknown_method_and_basis_rejected():
    with pytest.raises(CfourError, match="Unknown method"):
        build_keywords(CfourOptions(method="B3LYP"))
    with pytest.raises(CfourError, match="Unknown basis"):
        build_keywords(CfourOptions(basis="6-31G(d)"))


def test_cc_conv_requires_cc_method():
    with pytest.raises(CfourError, match="CC_CONV"):
        build_keywords(CfourOptions(method="HF", cc_conv=9))
    # MP2 has no CC amplitude equations either.
    with pytest.raises(CfourError, match="CC_CONV"):
        build_keywords(CfourOptions(method="MP2", cc_conv=9))
    assert "CC_CONV=9" in build_keywords(CfourOptions(method="CCSD", cc_conv=9))


def test_conv_range_validated():
    with pytest.raises(CfourError, match="SCF_CONV"):
        build_keywords(CfourOptions(scf_conv=0))
    with pytest.raises(CfourError, match="SCF_CONV"):
        build_keywords(CfourOptions(scf_conv=16))


def test_bad_multiplicity_and_reference_rejected():
    with pytest.raises(CfourError, match="Multiplicity"):
        build_keywords(CfourOptions(multiplicity=0))
    with pytest.raises(CfourError, match="Reference"):
        build_keywords(CfourOptions(reference="GHF"))


def test_extra_keywords_appended_and_deduplicated():
    keywords = build_keywords(CfourOptions(extra_keywords={"PRINT": "1"}))
    assert keywords[-1] == "PRINT=1"
    with pytest.raises(CfourError, match="duplicates"):
        build_keywords(CfourOptions(extra_keywords={"CALC": "MP2"}))


# ----------------------------------------------------------------------
# Expanded famous scope
# ----------------------------------------------------------------------

def test_expanded_methods():
    cases = {
        "MP3": "CALC=MP3",
        "SDQ-MP4": "CALC=SDQ-MP4",
        "MP4": "CALC=MP4",
        "CCD": "CALC=CCD",
        "CCSD[T]": "CALC=CCSD[T]",
        "CCSDT": "CALC=CCSDT",
        "CCSDT-3": "CALC=CCSDT-3",
        "CC2": "CALC=CC2",
        "CC3": "CALC=CC3",
        "QCISD": "CALC=QCISD",
        "QCISD(T)": "CALC=QCISD(T)",
        "CID": "CALC=CID",
        "CISD": "CALC=CISD",
        "LCCD": "CALC=LCCD",
        "LCCSD": "CALC=LCCSD",
        "UCC(4)": "CALC=UCC(4)",
    }
    for method, expected in cases.items():
        assert expected in build_keywords(CfourOptions(method=method)), method
    # MRCC-only / not-public-release levels stay excluded.
    for method in ("CCSDTQ", "FCI", "CASSCF", "B3LYP"):
        with pytest.raises(CfourError, match="Unknown method"):
            build_keywords(CfourOptions(method=method))


def test_expanded_bases():
    for basis in (
        "3-21G", "6-31G*", "6-311G**", "TZ", "TZP", "TZ2P", "PVQZ",
        "PV5Z", "PCVDZ", "PCVTZ", "AUG-PVQZ", "AUG-PV5Z", "D-AUG-PVDZ",
        "D-AUG-PVTZ", "cc-pVQZ", "cc-pV5Z", "cc-pCVDZ", "WMR", "ANO0",
        "ANO1", "ANO2", "ANO-RCC",
    ):
        assert f"BASIS={basis}" in build_keywords(CfourOptions(basis=basis)), basis


def test_frozen_core():
    assert "FROZEN_CORE=ON" in build_keywords(
        CfourOptions(method="MP2", frozen_core=True)
    )
    with pytest.raises(CfourError, match="FROZEN_CORE"):
        build_keywords(CfourOptions(method="HF", frozen_core=True))


def test_props():
    for props in ("FIRST_ORDER", "SECOND_ORDER", "NMR"):
        assert f"PROPS={props}" in build_keywords(CfourOptions(props=props))
    with pytest.raises(CfourError, match="Props"):
        build_keywords(CfourOptions(props="RAMAN"))


def test_iteration_and_lineq_keywords():
    keywords = build_keywords(CfourOptions(
        method="CCSD(T)", scf_maxcyc=200, cc_maxcyc=100, lineq_conv=10,
    ))
    assert "SCF_MAXCYC=200" in keywords
    assert "CC_MAXCYC=100" in keywords
    assert "LINEQ_CONV=10" in keywords
    with pytest.raises(CfourError, match="CC_MAXCYC"):
        build_keywords(CfourOptions(method="MP2", cc_maxcyc=10))
    with pytest.raises(CfourError, match="LINEQ_CONV"):
        build_keywords(CfourOptions(method="HF", lineq_conv=10))


def test_memory_keywords():
    keywords = build_keywords(CfourOptions(memory_size=500, memory_unit="MB"))
    assert "MEMORY_SIZE=500" in keywords
    assert "MEM_UNIT=MB" in keywords
    with pytest.raises(CfourError, match="MEM_UNIT"):
        build_keywords(CfourOptions(memory_size=1, memory_unit="XB"))


def test_symmetry_spherical_abcd_ccprog():
    keywords = build_keywords(CfourOptions(
        method="CCSD", symmetry=False, spherical=False,
        abcdtype="AOBASIS", cc_program="ECC",
    ))
    assert "SYMMETRY=OFF" in keywords
    assert "SPHERICAL=OFF" in keywords
    assert "ABCDTYPE=AOBASIS" in keywords
    assert "CC_PROGRAM=ECC" in keywords
    # Defaults emit none of these.
    plain = build_keywords(CfourOptions())
    assert not any(k.startswith(("SYMMETRY=", "SPHERICAL=", "ABCDTYPE=", "CC_PROGRAM="))
                   for k in plain)
    with pytest.raises(CfourError, match="ABCDTYPE"):
        build_keywords(CfourOptions(method="HF", abcdtype="AOBASIS"))
    with pytest.raises(CfourError, match="CC_PROGRAM"):
        build_keywords(CfourOptions(method="MP2", cc_program="ECC"))


def test_golden_opt_and_freq():
    text = generate_zmat(WATER, CfourOptions(
        title="Water opt", method="HF", basis="DZ", job="opt", geo_conv=6,
    ))
    assert text.splitlines()[-3:-1] == [
        "*CFOUR(CALC=SCF,BASIS=DZ,COORD=INTERNAL,UNITS=ANGSTROM,GEO_METHOD=NR",
        " GEO_CONV=6)",
    ]
    text = generate_zmat(WATER, CfourOptions(
        title="Water freq", method="MP2", basis="PVDZ", job="freq",
    ))
    assert text.splitlines()[-2] == (
        "*CFOUR(CALC=MP2,BASIS=PVDZ,COORD=INTERNAL,UNITS=ANGSTROM,VIB=FINDIF)"
    )


@pytest.mark.parametrize(
    "charge, multiplicity", [(0, 2), (1, 1), (10, 3), (11, 2), (0, 13)]
)
def test_impossible_multiplicity_is_refused(charge, multiplicity):
    with pytest.raises(CfourError, match="is not possible with"):
        generate_zmat(WATER, CfourOptions(charge=charge, multiplicity=multiplicity))


def test_electrons_are_counted_with_the_atomic_numbers():
    # Radium has 88 electrons, plutonium 94.
    for symbol in ("Ra", "Pu"):
        generate_zmat([(symbol, 0, 0, 0)], CfourOptions(charge=88))


def test_rhf_reference_is_refused_for_open_shells():
    with pytest.raises(CfourError, match="REFERENCE=RHF"):
        build_keywords(CfourOptions(multiplicity=3, reference="RHF"))
    assert "REFERENCE=RHF" in build_keywords(CfourOptions(reference="RHF"))


def test_basis_outside_the_list_is_written_with_a_remark():
    options = CfourOptions(basis="PWCVTZ")
    assert "BASIS=PWCVTZ" in build_keywords(options)
    assert "GENBAS" in job_warnings(options)[0]
    for basis in ("", "two words", "PVDZ,CHARGE=1"):
        with pytest.raises(CfourError, match="Unknown basis"):
            build_keywords(CfourOptions(basis=basis))


# -- Z-matrix of optimizations and frequencies --------------------------

ACETYLENE = [("C", 0, 0, 0.6), ("C", 0, 0, -0.6), ("H", 0, 0, 1.66), ("H", 0, 0, -1.66)]
#: S-configured CHFClBr: a wrong sign of the dihedrals gives its mirror image.
CHIRAL = [
    ("C", 0.0, 0.0, 0.0), ("H", 0.0, 0.0, 1.09), ("F", 1.27, 0.0, -0.45),
    ("Cl", -0.83, 1.44, -0.59), ("Br", -0.91, -1.58, -0.64),
]


def _sub(a, b):
    return [x - y for x, y in zip(a, b)]


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _cross(a, b):
    return [a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3)]


def _unit(a):
    return [x / math.sqrt(_dot(a, a)) for x in a]


def _cartesian(geometry, variables):
    """Coordinates of the real atoms, by the rules of the CFOUR manual."""
    values = {name: float(value) for name, value in (v.split("=") for v in variables)}
    points, real = [], []
    for line in geometry:
        fields = line.split(" ")
        places = [points[int(i) - 1] for i in fields[1::2]]
        numbers = [values[name.rstrip("*")] for name in fields[2::2]]
        if not places:
            point = [0.0, 0.0, 0.0]
        elif len(places) == 1:
            point = [0.0, 0.0, numbers[0]]
        else:
            axis = _unit(_sub(places[1], places[0]))
            side, angle = [1.0, 0.0, 0.0], math.radians(numbers[1])
            if len(places) == 3:
                bond = _sub(places[2], places[1])
                along = _dot(bond, axis)
                flat = _unit([x - along * y for x, y in zip(bond, axis)])
                turn, across = math.radians(numbers[2]), _cross(axis, flat)
                side = [math.cos(turn) * x - math.sin(turn) * y for x, y in zip(flat, across)]
            point = [
                p + numbers[0] * (math.cos(angle) * x + math.sin(angle) * y)
                for p, x, y in zip(places[0], axis, side)
            ]
        points.append(point)
        if fields[0] != "X":
            real.append(point)
    return real


def _shape(points):
    """Distances, and signed volumes that a mirror image has the other way round."""
    distances = [math.dist(a, b) for a, b in itertools.combinations(points, 2)]
    volumes = [
        _dot(_sub(b, a), _cross(_sub(c, a), _sub(d, a)))
        for a, b, c, d in itertools.combinations(points, 4)
    ]
    return distances + volumes


@pytest.mark.parametrize("atoms", [WATER, ACETYLENE, CHIRAL])
def test_zmatrix_gives_the_same_structure(atoms):
    atoms = [(a.symbol, a.x, a.y, a.z) if hasattr(a, "symbol") else a for a in atoms]
    for order in itertools.permutations(range(len(atoms))):
        chosen = [atoms[i] for i in order]
        geometry, variables = zmatrix(chosen, optimize=True)
        assert [g.split()[0] for g in geometry if g[:2] != "X "] == [a[0] for a in chosen]
        rebuilt = _shape(_cartesian(geometry, variables))
        assert rebuilt == pytest.approx(_shape([a[1:] for a in chosen]), abs=1e-6)
        # Every internal degree of freedom of the atoms, and no more.
        assert sum(g.count("*") for g in geometry) == 3 * len(atoms) - 6


def test_linear_group_gets_a_dummy_atom_that_is_not_optimized():
    text = generate_zmat(ACETYLENE, CfourOptions(job="opt"))
    geometry, variables = text.split("\n\n")[:2]
    dummies = [line for line in geometry.splitlines() if line.startswith("X ")]
    assert dummies and not any("*" in line for line in dummies)
    angles = [float(v.split("=")[1]) for v in variables.splitlines() if v[0] == "A"]
    assert all(20 < angle < 160 for angle in angles)


def test_only_an_optimization_has_stars():
    text = generate_zmat(WATER, CfourOptions(job="freq"))
    assert "*" not in text.split("*CFOUR")[0]
    assert "COORD=INTERNAL" in text
    assert "COORD=CARTESIAN" in generate_zmat(WATER, CfourOptions(job="sp"))


def test_variable_names_have_at_most_three_characters():
    chain = [("H", 0.8 * (i % 2), 0.3 * (i % 3), 0.9 * i) for i in range(150)]
    geometry, variables = zmatrix(chain, optimize=False)
    names = [v.split("=")[0] for v in variables]
    assert max(map(len, names)) == 3
    assert len(set(names)) == len(names)


@pytest.mark.parametrize("atoms", [[("He", 0, 0, 0)], [("H", 0, 0, 0), ("H", 0, 0, 0)]])
def test_jobs_without_a_zmatrix_are_refused(atoms):
    with pytest.raises(CfourError):
        generate_zmat(atoms, CfourOptions(job="opt"))
