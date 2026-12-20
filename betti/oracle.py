"""An independent checker for persistence certificates.

This module deliberately shares no arithmetic with the rest of betti: it has
its own rational reader, primality test, modular inverse, boundary operator
and sparse vectors.  Given a certificate it checks that

  * the listed simplices form a filtered simplicial complex in a valid order,
  * V is unit upper triangular and R = dV over F_prime,
  * the nonempty columns of R have distinct pivots below their own index, and
    every pivot column is a birth column,
  * the barcodes claimed in the certificate are exactly the bars read off
    those pivots (zero-length bars excluded).

Because V is invertible and upper triangular, R spans the same column space
as the boundary columns up to every index, and the distinct pivots make R an
echelon form.  The standard persistence theorem then forces the barcodes, so
checking the witness is enough; the checker never has to trust the reduction
that produced it.

A malformed certificate raises InputError.  A well-formed certificate with a
false claim yields a list of problem strings.
"""

from __future__ import annotations

import re
from collections import Counter
from fractions import Fraction

from .errors import InputError

CLAIMS = ("persistence",)

_INT = re.compile(r"^[+-]?[0-9]+$")
_FRAC = re.compile(r"^([+-]?[0-9]+)/([0-9]+)$")
_DEC = re.compile(r"^([+-]?)([0-9]+)\.([0-9]+)$")
_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def supported_claims():
    return list(CLAIMS)


# -- the oracle's own arithmetic -------------------------------------------


def _rational(text):
    if not isinstance(text, str):
        raise ValueError("not a string")
    if _INT.match(text):
        return Fraction(int(text))
    match = _FRAC.match(text)
    if match:
        if int(match.group(2)) == 0:
            raise ValueError("zero denominator")
        return Fraction(int(match.group(1)), int(match.group(2)))
    match = _DEC.match(text)
    if match:
        sign = -1 if match.group(1) == "-" else 1
        digits = match.group(2) + match.group(3)
        return sign * Fraction(int(digits), 10 ** len(match.group(3)))
    raise ValueError("not a rational number")


def _is_prime(n):
    if n < 2:
        return False
    for p in _BASES:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _boundary(simplex):
    if len(simplex) <= 1:
        return ()
    out = []
    for i in range(len(simplex)):
        out.append((simplex[:i] + simplex[i + 1:], 1 if i % 2 == 0 else -1))
    return tuple(out)


def _simplex_label(simplex):
    return "{" + ",".join(str(v) for v in simplex) + "}"


def _rational_label(value):
    if value is None:
        return "inf"
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def _bar_label(birth, death):
    return f"[{_rational_label(birth)}, {_rational_label(death)})"


def _bar_key(item):
    birth, death = item
    tail = (1, Fraction(0)) if death is None else (0, death)
    return (birth, tail)


def _is_int(value):
    return isinstance(value, int) and not isinstance(value, bool)


# -- reading the certificate ------------------------------------------------


def _read_simplices(raw):
    if not isinstance(raw, list):
        raise InputError("'simplices' must be a list")
    simplices = []
    for k, item in enumerate(raw):
        if not isinstance(item, list) or not all(_is_int(v) for v in item):
            raise InputError(f"simplices[{k}] is not a list of vertex numbers")
        if not item:
            raise InputError(f"simplices[{k}] is empty")
        if any(v < 0 for v in item):
            raise InputError(f"simplices[{k}] has a negative vertex number")
        if any(a >= b for a, b in zip(item, item[1:])):
            raise InputError(f"simplices[{k}] vertices must be strictly increasing")
        simplices.append(tuple(item))
    return simplices


def _read_values(raw):
    if not isinstance(raw, list):
        raise InputError("'values' must be a list of rational strings")
    values = []
    for k, text in enumerate(raw):
        if not isinstance(text, str):
            raise InputError(f"values[{k}] is not a string")
        try:
            values.append(_rational(text))
        except ValueError:
            raise InputError(f"values[{k}] is not a rational number: {text!r}") from None
    return values


def _read_columns(raw):
    if not isinstance(raw, list):
        raise InputError("'reduce' must be a list of columns")
    columns = []
    for k, item in enumerate(raw):
        if not isinstance(item, dict):
            raise InputError(f"reduce[{k}] is not an object")
        pair = []
        for key in ("r", "v"):
            if key not in item:
                raise InputError(f"reduce[{k}] has no {key!r} field")
            entries = item[key]
            if not isinstance(entries, list):
                raise InputError(f"reduce[{k}].{key} must be a list of [index, coefficient] pairs")
            parsed = []
            for entry in entries:
                if (
                    not isinstance(entry, list)
                    or len(entry) != 2
                    or not _is_int(entry[0])
                    or not _is_int(entry[1])
                ):
                    raise InputError(
                        f"reduce[{k}].{key} has an entry that is not an [index, coefficient] pair"
                    )
                parsed.append((entry[0], entry[1]))
            pair.append(parsed)
        columns.append((pair[0], pair[1]))
    return columns


def _read_barcodes(raw):
    if not isinstance(raw, list):
        raise InputError("'barcodes' must be a list")
    groups = []
    for k, group in enumerate(raw):
        if not isinstance(group, dict):
            raise InputError(f"barcodes[{k}] is not an object")
        if "dim" not in group:
            raise InputError(f"barcodes[{k}] has no 'dim' field")
        if "bars" not in group:
            raise InputError(f"barcodes[{k}] has no 'bars' field")
        dim = group["dim"]
        if not _is_int(dim) or dim < 0:
            raise InputError(f"barcodes[{k}].dim is not a nonnegative integer")
        bars = group["bars"]
        if not isinstance(bars, list):
            raise InputError(f"barcodes[{k}].bars is not a list")
        parsed = []
        for m, bar in enumerate(bars):
            if not isinstance(bar, list) or len(bar) != 2:
                raise InputError(f"barcodes[{k}].bars[{m}] is not a [birth, death] pair")
            birth_text, death_text = bar
            try:
                birth = _rational(birth_text)
            except ValueError:
                raise InputError(
                    f"barcodes[{k}].bars[{m}] birth {birth_text!r} is not a rational number"
                ) from None
            if death_text is None:
                death = None
            else:
                try:
                    death = _rational(death_text)
                except ValueError:
                    raise InputError(
                        f"barcodes[{k}].bars[{m}] death {death_text!r} is not a rational number or null"
                    ) from None
            parsed.append((birth, death))
        groups.append((dim, parsed))
    return groups


def verify(cert):
    """Return the list of problems found in a persistence certificate."""
    if not isinstance(cert, dict):
        raise InputError("a certificate must be a JSON object")
    claim = cert.get("claim")
    if not isinstance(claim, str):
        raise InputError("a certificate must have a string 'claim'")
    if claim not in CLAIMS:
        raise InputError(f"unknown certificate claim {claim!r}; expected 'persistence'")
    for key in ("prime", "simplices", "values", "reduce", "barcodes"):
        if key not in cert:
            raise InputError(f"certificate has no {key!r} field")
    prime = cert["prime"]
    if not _is_int(prime):
        raise InputError("'prime' must be an integer")
    if not _is_prime(prime):
        raise InputError(f"'prime' must be a prime number, got {prime}")

    simplices = _read_simplices(cert["simplices"])
    values = _read_values(cert["values"])
    columns = _read_columns(cert["reduce"])
    claimed_groups = _read_barcodes(cert["barcodes"])
    if not simplices:
        raise InputError("certificate lists no simplices")

    problems = []
    n = len(simplices)
    if len(values) != n:
        problems.append(f"values has {len(values)} entries but there are {n} simplices")
    if len(columns) != n:
        problems.append(f"reduce has {len(columns)} columns but there are {n} simplices")
    if problems:
        return problems

    # -- the filtered complex ---------------------------------------------
    seen = {}
    duplicated = False
    for i, simplex in enumerate(simplices):
        if simplex in seen:
            problems.append(
                f"simplices {seen[simplex]} and {i} are both {_simplex_label(simplex)}"
            )
            duplicated = True
        else:
            seen[simplex] = i
    if duplicated:
        return problems

    for i in range(1, n):
        if values[i] < values[i - 1]:
            problems.append(
                f"simplex {i} has value {_rational_label(values[i])} below simplex {i - 1} "
                f"with value {_rational_label(values[i - 1])}"
            )
    for i, simplex in enumerate(simplices):
        for face, _ in _boundary(simplex):
            j = seen.get(face)
            if j is None:
                problems.append(
                    f"simplex {_simplex_label(simplex)} (index {i}) is missing its face "
                    f"{_simplex_label(face)}"
                )
            elif j > i:
                problems.append(
                    f"simplex {_simplex_label(simplex)} at index {i} comes before its face "
                    f"{_simplex_label(face)} at index {j}"
                )

    # -- V and R as sparse columns ----------------------------------------
    rcols = []
    vcols = []
    for j in range(n):
        r_entries, v_entries = columns[j]
        rcol = {}
        vcol = {}
        for key, entries, target in (("r", r_entries, rcol), ("v", v_entries, vcol)):
            for index, coeff in entries:
                if not 0 <= index < n:
                    problems.append(
                        f"reduce[{j}].{key} refers to index {index} outside 0..{n - 1}"
                    )
                    continue
                if not 1 <= coeff < prime:
                    problems.append(
                        f"reduce[{j}].{key} has coefficient {coeff} at index {index}, "
                        f"not reduced modulo {prime}"
                    )
                    continue
                if index in target:
                    problems.append(f"reduce[{j}].{key} lists index {index} twice")
                    continue
                target[index] = coeff
        rcols.append(rcol)
        vcols.append(vcol)

    for j in range(n):
        vcol = vcols[j]
        got = vcol.get(j)
        if got != 1:
            if got is None:
                problems.append(f"column {j}: V has no coefficient 1 at index {j}")
            else:
                problems.append(f"column {j}: V has coefficient {got} at index {j}, expected 1")
        for index in sorted(vcol):
            if index > j:
                problems.append(f"column {j}: V has an entry at index {index} above the diagonal")

    # -- dV = R, column by column -----------------------------------------
    for j in range(n):
        rcol = rcols[j]
        vcol = vcols[j]
        d_v = {}
        for index, coeff in vcol.items():
            for face, sign in _boundary(simplices[index]):
                k = seen.get(face)
                if k is None:
                    continue
                value = (d_v.get(k, 0) + coeff * sign) % prime
                if value:
                    d_v[k] = value
                else:
                    d_v.pop(k, None)
        for k in sorted(set(d_v) | set(rcol)):
            left = d_v.get(k, 0)
            right = rcol.get(k, 0)
            if left != right:
                problems.append(
                    f"column {j}: dV differs from R at index {k} (dV has {left}, R has {right})"
                )
                break

    # -- the pivots of R ---------------------------------------------------
    pivot_of = {}
    for j in range(n):
        rcol = rcols[j]
        for index in sorted(rcol):
            if index >= j:
                problems.append(
                    f"column {j}: R has an entry at index {index}, not below the column index"
                )
        if not rcol:
            continue
        low = max(rcol)
        if low >= j:
            continue
        if low in pivot_of:
            problems.append(f"columns {pivot_of[low]} and {j} share the pivot {low}")
            continue
        pivot_of[low] = j
    for low, j in sorted(pivot_of.items(), key=lambda item: item[1]):
        if rcols[low]:
            problems.append(
                f"column {j} has pivot {low}, but column {low} is not a birth column"
            )

    # -- barcodes read off the pivots -------------------------------------
    derived = {}

    def add_bar(dim, birth, death):
        derived.setdefault(dim, Counter())[(birth, death)] += 1

    for low, j in pivot_of.items():
        if values[j] > values[low]:
            add_bar(len(simplices[low]) - 1, values[low], values[j])
    pivots = set(pivot_of)
    for j in range(n):
        if not rcols[j] and j not in pivots:
            add_bar(len(simplices[j]) - 1, values[j], None)

    claimed = {}
    for dim, bars in claimed_groups:
        bucket = claimed.setdefault(dim, Counter())
        for birth, death in bars:
            if death is not None and death <= birth:
                problems.append(
                    f"dimension {dim}: claimed bar {_bar_label(birth, death)} has death not above birth"
                )
                continue
            bucket[(birth, death)] += 1

    for dim in sorted(set(derived) | set(claimed)):
        want = derived.get(dim, Counter())
        got = claimed.get(dim, Counter())
        for birth, death in sorted((want - got).keys(), key=_bar_key):
            for _ in range((want - got)[(birth, death)]):
                problems.append(
                    f"dimension {dim}: the reduction gives bar {_bar_label(birth, death)}, "
                    f"which the certificate omits"
                )
        for birth, death in sorted((got - want).keys(), key=_bar_key):
            for _ in range((got - want)[(birth, death)]):
                problems.append(
                    f"dimension {dim}: certificate bar {_bar_label(birth, death)} "
                    f"is not produced by the reduction"
                )
    return problems
