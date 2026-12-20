"""Simplices, their boundaries, and the rational numbers used as values."""

from __future__ import annotations

import re
from fractions import Fraction

from .errors import InputError

_INT = re.compile(r"^[+-]?[0-9]+$")
_FRAC = re.compile(r"^([+-]?[0-9]+)/([0-9]+)$")
_DEC = re.compile(r"^([+-]?)([0-9]+)\.([0-9]+)$")


def parse_rational(text, where=None):
    """Read an exact rational: '3', '-1/2' or '0.25' (decimals are exact)."""
    if _INT.match(text):
        return Fraction(int(text))
    match = _FRAC.match(text)
    if match:
        denominator = int(match.group(2))
        if denominator == 0:
            raise InputError(f"zero denominator in {text!r}", where)
        return Fraction(int(match.group(1)), denominator)
    match = _DEC.match(text)
    if match:
        sign = -1 if match.group(1) == "-" else 1
        digits = match.group(2) + match.group(3)
        return sign * Fraction(int(digits), 10 ** len(match.group(3)))
    raise InputError(f"expected a rational number, got {text!r}", where)


def format_rational(value):
    """Canonical text for a Fraction: '3' or '3/2'."""
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def simplex_text(simplex):
    """Human text for a simplex given as a tuple of ascending vertices."""
    return "{" + ",".join(str(v) for v in simplex) + "}"


def boundary(simplex):
    """Faces of codimension one with their signs: d{v0,...,vk} = sum (-1)^i {..v_i..}.

    A vertex has an empty boundary.  The signs alternate starting with +1 for
    dropping the first vertex.
    """
    if len(simplex) <= 1:
        return ()
    out = []
    for i in range(len(simplex)):
        face = simplex[:i] + simplex[i + 1:]
        out.append((face, 1 if i % 2 == 0 else -1))
    return tuple(out)


def simplex_dimension(simplex):
    return len(simplex) - 1
