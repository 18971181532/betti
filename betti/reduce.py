"""Column reduction of boundary matrices over F_p.

The input filtration is put in canonical order (by value, then dimension,
then vertices).  Column j of the boundary matrix is reduced by adding earlier
columns whose pivot equals the current pivot, so the reduced matrix R is in
column echelon form.  The same row operations are tracked applied to the
identity, giving an upper triangular matrix V with R = dV.  This is the
standard persistence algorithm of Zomorodian and Carlsson; the pair (R, V) is
also exactly the witness a certificate hands to the oracle.

Reading the pairs off R:
  * column j empty               -> sigma_j is a birth
  * column j has pivot i         -> the class born at i dies at j
  * birth i that is never a pivot -> the class survives to the end
Bars of zero length (death value == birth value) are not recorded.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

from .errors import InternalError
from .field import check_prime, inverse
from .simplex import boundary, format_rational


@dataclass(frozen=True)
class Bar:
    """One persistence interval; death None means [birth, infinity)."""

    dim: int
    birth: Fraction
    death: Fraction | None


def bar_text(bar):
    end = "inf" if bar.death is None else format_rational(bar.death)
    return f"[{format_rational(bar.birth)}, {end})"


def _bar_key(bar):
    tail = (1, Fraction(0)) if bar.death is None else (0, bar.death)
    return (bar.dim, bar.birth, tail)


def _add_scaled(base, other, factor, p):
    out = dict(base)
    for index, coeff in other.items():
        value = (out.get(index, 0) + factor * coeff) % p
        if value:
            out[index] = value
        else:
            out.pop(index, None)
    return out


class Reduction:
    """The reduced boundary matrix and everything read off it."""

    __slots__ = (
        "prime",
        "simplices",
        "values",
        "columns_r",
        "columns_v",
        "pairs",
        "infinite",
        "barcodes",
    )

    def __init__(self, prime, simplices, values, columns_r, columns_v):
        self.prime = prime
        self.simplices = simplices
        self.values = values
        self.columns_r = columns_r
        self.columns_v = columns_v

        pairs = []
        pivots = set()
        for j, column in enumerate(columns_r):
            if column:
                low = max(column)
                pairs.append((low, j))
                pivots.add(low)
        self.pairs = pairs
        self.infinite = [
            j for j in range(len(simplices)) if not columns_r[j] and j not in pivots
        ]

        bars = []
        for low, j in pairs:
            if values[j] > values[low]:
                bars.append(Bar(len(simplices[low]) - 1, values[low], values[j]))
        for j in self.infinite:
            bars.append(Bar(len(simplices[j]) - 1, values[j], None))
        bars.sort(key=_bar_key)
        self.barcodes = bars

    # -- derived data -----------------------------------------------------

    @property
    def size(self):
        return len(self.simplices)

    @property
    def max_dim(self):
        return max(len(s) for s in self.simplices) - 1

    @property
    def vertices(self):
        return tuple(sorted({v for s in self.simplices for v in s}))

    @property
    def dimensions(self):
        return [len(s) - 1 for s in self.simplices]

    def bars_by_dim(self):
        table = {dim: [] for dim in range(self.max_dim + 1)}
        for bar in self.barcodes:
            table[bar.dim].append(bar)
        return table

    def betti(self):
        """Betti numbers over F_p: one entry per dimension, zero included."""
        counts = {dim: 0 for dim in range(self.max_dim + 1)}
        for j in self.infinite:
            counts[len(self.simplices[j]) - 1] += 1
        return counts

    def betti_at(self, t):
        """Betti numbers of the sublevel set {value <= t}."""
        t = Fraction(t)
        counts = {dim: 0 for dim in range(self.max_dim + 1)}
        for bar in self.barcodes:
            if bar.birth <= t and (bar.death is None or t < bar.death):
                counts[bar.dim] += 1
        return counts

    def euler_characteristic(self):
        return sum(-1 if (len(s) - 1) % 2 else 1 for s in self.simplices)


def reduce_filtration(filtration, prime=2):
    """Reduce the boundary matrix of a Filtration over F_prime."""
    check_prime(prime)
    ordered = filtration.ordered()
    simplices = ordered.simplices
    values = ordered.values
    index = {s: i for i, s in enumerate(simplices)}
    n = len(simplices)

    columns_r = []
    columns_v = []
    pivot_column = {}

    for j in range(n):
        column = {}
        for face, sign in boundary(simplices[j]):
            coeff = sign % prime
            if coeff:
                column[index[face]] = coeff
        kernel = {j: 1}
        while column:
            low = max(column)
            k = pivot_column.get(low)
            if k is None:
                break
            factor = (-column[low] * inverse(columns_r[k][low], prime)) % prime
            column = _add_scaled(column, columns_r[k], factor, prime)
            kernel = _add_scaled(kernel, columns_v[k], factor, prime)
        if column:
            low = max(column)
            if low >= j:
                raise InternalError("a reduced column has a pivot at or above its own index")
            pivot_column[low] = j
        columns_r.append(column)
        columns_v.append(kernel)

    # Invariants the certificate format relies on.
    for j, kernel in enumerate(columns_v):
        if kernel.get(j) != 1 or any(i > j for i in kernel):
            raise InternalError(f"V column {j} is not unit upper triangular")
    for j, column in enumerate(columns_r):
        if not column:
            continue
        low = max(column)
        if columns_r[low]:
            raise InternalError(f"pivot {low} of column {j} is not a birth column")

    return Reduction(prime, simplices, values, columns_r, columns_v)
