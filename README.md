# MoleditPy CFOUR Input Generator

[![Tests](https://github.com/HiroYokoyama/moleditpy_cfour_input_generator/actions/workflows/tests.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_cfour_input_generator/actions/workflows/tests.yml)
[![GitHub tag](https://img.shields.io/github/v/tag/HiroYokoyama/moleditpy_cfour_input_generator?label=version)](https://github.com/HiroYokoyama/moleditpy_cfour_input_generator/tags)
[![GitHub Downloads](https://img.shields.io/github/downloads/HiroYokoyama/moleditpy_cfour_input_generator/total)](https://github.com/HiroYokoyama/moleditpy_cfour_input_generator/releases)

A [MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor) plugin that
writes **[CFOUR](https://www.cfour.de/)** (*Coupled-Cluster techniques for Computational Chemistry*)
input files (`ZMAT`) from the molecule currently open in MoleditPy, with a
live preview of the complete input before you save.

## What it does

- **Jobs** — single point, geometry optimization (`GEO_METHOD` /
  `GEO_CONV` / `GEO_MAXCYC` / `GEO_MAXSTEP`) and harmonic frequencies
  (`VIB=ANALYTIC` / `EXACT` / `FINDIF`, with `FD_CALCTYPE` /
  `FD_STEPSIZE` / `FD_PROJECT` for finite differences)
- **Methods (`CALC`)** — HF, MP2, MP3, SDQ-MP4, MP4, CCD, CCSD,
  CCSD(T), CCSD[T], CCSDT and the CCSDT-n family, CC2, CC3, QCISD,
  QCISD(T), CID, CISD, LCCD, LCCSD, UCC(4)
- **Basis sets (`BASIS`)** — the standard sets known to CFOUR: Pople
  (STO-3G … 6-311G**), Dunning–Huzinaga (DZ, DZP, TZ, TZP, TZ2P),
  correlation-consistent (PVXZ, PCVXZ, AUG-PVXZ, D-AUG-PVXZ and the
  cc-pVXZ / cc-pCVXZ spellings) and ANO sets (ANO0–2, ANO-RCC, WMR)
- **Molecular state** — charge and multiplicity are read from the
  molecule (open-shell jobs default to a UHF reference; ROHF can be
  selected), `REFERENCE`, `PROPS` (first-order properties such as
  dipole moments, second-order polarizabilities, NMR shifts),
  `FROZEN_CORE`, `SYMMETRY`, `SPHERICAL`
- **Convergence & resources** — `SCF_CONV` / `SCF_MAXCYC`, `CC_CONV` /
  `CC_MAXCYC`, `LINEQ_CONV`, `ABCDTYPE`, `CC_PROGRAM`, `MEMORY_SIZE`
- **Geometry** — Cartesian coordinates (`COORD=CARTESIAN`), Angström
  (Bohr available at generator level)

Every keyword spelling was verified against the official CFOUR
documentation — see [design.md](design.md) for the verified keyword
table, sources, excluded items, and how this plugin follows the
conventions of the other (non-Pro) MoleditPy input generators.

> **Cartesian caveat.** The CFOUR documentation states that with
> Cartesian coordinates only single-point calculations can be
> performed, and that geometry optimizations are documented for
> Z-matrix input with `*`-marked variables. The optimization and
> frequency keywords emitted by this plugin follow the official
> keyword list, and the dialog shows this caveat for those jobs; for
> a calculation exactly as documented in the manual, combine the
> generated keywords with a Z-matrix geometry section.

## Install

Plugin Manager → install from the MoleditPy plugin registry, or drop
the `cfour_input_generator` folder into your MoleditPy plugins
directory.

## Use

**File → Export → CFOUR Input (ZMAT)...** (the dialog also appears
in the Plugins menu). Choose the job, method and basis, check the
preview, and use **Save Input...** — the default file name is `ZMAT`,
as a CFOUR run requires. If the Job Manager plugin is installed,
**Submit to Cluster...** saves the input and hands it to Job Manager
for submission to a remote cluster.

## Running CFOUR

A CFOUR run needs the basis-set file `GENBAS` in the same directory
as `ZMAT` (see the "Running Cfour" page of the CFOUR documentation).
This plugin only writes `ZMAT`.

## Development

```bash
python -m pytest tests/
```

The input generation itself lives in
`cfour_input_generator/generator.py` and is pure Python (no Qt), so
it can be used and tested outside MoleditPy:

```python
from cfour_input_generator.generator import Atom, CfourOptions, generate_zmat

zmat = generate_zmat(
    [Atom("O", 0, 0, 0), Atom("H", 0.757, 0.586, 0), Atom("H", -0.757, 0.586, 0)],
    CfourOptions(method="CCSD(T)", basis="cc-pVTZ"),
)
```

## License

LGPL-3.0-or-later. See `LICENSE` / `LICENSING.md`.
