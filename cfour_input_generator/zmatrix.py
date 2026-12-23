"""Z-matrix of a Cartesian structure, for CFOUR optimizations and frequencies.

The rules come from the "Molecular Geometry Input" page of the CFOUR manual:
variable names of up to three characters, one space between the fields, no
bond angle of 0 or 180 degrees, dummy atoms (``X``) for linear arrangements,
and a ``*`` after each variable that is optimized. The atoms keep their order.
"""

from __future__ import annotations

import math

#: Bond angles outside this range (degrees) are not used in the Z-matrix.
_MIN_ANGLE, _MAX_ANGLE = 20.0, 160.0
#: Another reference atom counts as a neighbour up to this multiple of the
#: shortest distance. A farther one would hide a linear group.
_NEIGHBOUR = 1.5
_LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"


class ZMatrixError(ValueError):
    """Raised when no Z-matrix can be written for the structure."""


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _norm(a):
    return math.sqrt(_dot(a, a))


def _angle(a, b, c):
    """Angle a-b-c in degrees."""
    u, v = _sub(a, b), _sub(c, b)
    return math.degrees(math.atan2(_norm(_cross(u, v)), _dot(u, v)))


def _dihedral(a, b, c, d):
    """Dihedral a-b-c-d in degrees; positive for a right-handed turn about b-c."""
    axis = _sub(c, b)
    n1, n2 = _cross(_sub(b, a), axis), _cross(axis, _sub(d, c))
    y = _dot(_cross(n1, n2), axis) / _norm(axis)
    return math.degrees(math.atan2(y, _dot(n1, n2)))


def _usable(angle):
    return _MIN_ANGLE <= angle <= _MAX_ANGLE


def _name(kind, number):
    if number < 100:
        return f"{kind}{number}"
    first, second = divmod(number - 100, 36)
    if first >= len(_LETTERS):
        raise ZMatrixError("The molecule is too large for the variable names of CFOUR")
    return f"{kind}{_LETTERS[first]}{('0123456789' + _LETTERS)[second]}"


class _Builder:
    def __init__(self, optimize):
        self.optimize = optimize
        self.points = []  # every line, dummy atoms included
        self.lines = []
        self.values = []

    def add(self, symbol, xyz, references, fixed=False, fixed_dihedral=False):
        """Write the line of one atom; *references* are indices of earlier lines."""
        number = len(self.points) + 1
        chain = [xyz, *(self.points[i] for i in references)]
        numbers = []
        if references:
            numbers.append(_norm(_sub(chain[0], chain[1])))
        if len(references) > 1:
            numbers.append(_angle(*chain[:3]))
        if len(references) > 2:
            numbers.append(_dihedral(*chain[:4]))
        fields = [symbol]
        for kind, reference, value in zip("RAD", references, numbers):
            name = _name(kind, number)
            star = self.optimize and not fixed and not (kind == "D" and fixed_dihedral)
            fields += [str(reference + 1), name + ("*" if star else "")]
            self.values.append(f"{name}={value:.8f}")
        self.lines.append(" ".join(fields))
        self.points.append(xyz)

    def nearest(self, xyz, exclude=()):
        """Earlier lines by their distance from *xyz*."""
        order = [i for i in range(len(self.points)) if i not in exclude]
        return sorted(order, key=lambda i: _norm(_sub(self.points[i], xyz)))

    def references(self, xyz, first):
        """The second and third reference of an atom bound to *first*, or None."""
        points, origin = self.points, self.points[first]
        around = self.nearest(origin, (first,))
        limit = _NEIGHBOUR * _norm(_sub(points[around[0]], origin))
        for second in around:
            if _norm(_sub(points[second], origin)) > limit:
                break
            if not _usable(_angle(xyz, origin, points[second])):
                continue
            if len(points) == 2:
                return (second,)
            for third in around:
                if third != second and _usable(
                    _angle(origin, points[second], points[third])
                ):
                    return second, third
        return None

    def add_dummy(self, first):
        """Dummy atom 1 away from *first*, at 90 degrees to its nearest neighbour."""
        points, origin = self.points, self.points[first]
        second = self.nearest(origin, (first,))[0]
        axis = _sub(points[second], origin)
        axis = tuple(x / _norm(axis) for x in axis)
        references = (first, second)
        side = None
        others = [i for i in range(len(points)) if i not in references]
        if others:
            third = max(
                others,
                key=lambda i: math.sin(
                    math.radians(_angle(origin, points[second], points[i]))
                ),
            )
            references += (third,)
            side = _sub(points[third], points[second])
        else:
            side = min(((1, 0, 0), (0, 1, 0), (0, 0, 1)), key=lambda e: abs(_dot(e, axis)))
        along = _dot(side, axis)
        side = tuple(s - along * a for s, a in zip(side, axis))
        length = _norm(side)
        dummy = tuple(o - s / length for o, s in zip(origin, side))
        self.add("X", dummy, references, fixed=True)


def zmatrix(atoms, optimize):
    """(geometry lines, variable lines) of ``(symbol, x, y, z)`` tuples.

    With *optimize* the internal coordinates of the real atoms are marked.
    """
    if len(atoms) < 2:
        raise ZMatrixError("This job needs a molecule of at least two atoms")
    build = _Builder(optimize)
    for index, (symbol, *xyz) in enumerate(atoms):
        xyz = tuple(xyz)
        order = build.nearest(xyz)
        if order and _norm(_sub(build.points[order[0]], xyz)) < 1e-3:
            raise ZMatrixError("Two atoms are at the same place")
        order = [i for i in order if not build.lines[i].startswith("X ")]
        if index < 2:
            build.add(symbol, xyz, tuple(order))
            continue
        first = order[0]
        found = build.references(xyz, first)
        if found is None:
            build.add_dummy(first)
            found = build.references(xyz, first)
        if found is None:
            raise ZMatrixError(f"No Z-matrix could be made for atom {index + 1} ({symbol})")
        # Three atoms are always in one plane, which the dummy atom only turns.
        build.add(symbol, xyz, (first, *found), fixed_dihedral=index == 2)
    return build.lines, build.values
