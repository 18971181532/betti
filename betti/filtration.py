"""Filtered simplicial complexes and the three ways betti builds them.

A filtration is a finite simplicial complex in which every simplex carries a
rational value, and a face never enters after a coface that contains it.  The
three builders are:

explicit(entries)                 listed simplices, listed or inferred values
lower_star(simplices, values)     value(simplex) = max value of its vertices
flag(edges, vertex_values, cap)   clique complex of a weighted graph

The internal order used for reduction is canonical: by value, then by
dimension, then by the vertex tuple.  Sorting by dimension inside equal values
is what guarantees that every face precedes its cofaces.
"""

from __future__ import annotations

from fractions import Fraction

from .errors import InputError
from .simplex import format_rational, simplex_text

MAX_FLAG_SIMPLICES = 5000


def canonical_key(simplex, value):
    return (value, len(simplex), simplex)


def _normalise(vertices, where=None):
    if len(vertices) == 0:
        raise InputError("a simplex needs at least one vertex", where)
    seen = set()
    for v in vertices:
        if isinstance(v, bool) or not isinstance(v, int) or v < 0:
            raise InputError(f"vertex {v!r} is not a nonnegative integer", where)
        if v in seen:
            raise InputError(f"vertex {v} appears twice in one simplex", where)
        seen.add(v)
    return tuple(sorted(vertices))


def _proper_faces(simplex):
    """Every nonempty proper subset of a simplex, as ascending tuples."""
    n = len(simplex)
    for mask in range(1, (1 << n) - 1):
        yield tuple(simplex[i] for i in range(n) if (mask >> i) & 1)


class Filtration:
    """A finite simplicial complex with a rational value on every simplex."""

    __slots__ = ("simplices", "values")

    def __init__(self, simplices, values, where=None):
        simplices = list(simplices)
        values = [Fraction(v) for v in values]
        if len(simplices) != len(values):
            raise InputError("simplices and values have different lengths", where)
        if not simplices:
            raise InputError("a complex must contain at least one simplex", where)
        index = {}
        for k, simplex in enumerate(simplices):
            if tuple(sorted(simplex)) != tuple(simplex) or len(set(simplex)) != len(simplex):
                raise InputError(
                    f"simplex {simplex_text(tuple(simplex))} is not a sorted tuple of distinct vertices",
                    where,
                )
            if simplex in index:
                raise InputError(f"simplex {simplex_text(simplex)} is listed twice", where)
            index[simplex] = k
        for k, simplex in enumerate(simplices):
            if len(simplex) < 2:
                continue
            for i in range(len(simplex)):
                face = simplex[:i] + simplex[i + 1:]
                j = index.get(face)
                if j is None:
                    raise InputError(
                        f"simplex {simplex_text(simplex)} is missing its face {simplex_text(face)}",
                        where,
                    )
                if values[j] > values[k]:
                    raise InputError(
                        f"face {simplex_text(face)} of {simplex_text(simplex)} has value "
                        f"{format_rational(values[j])} above the simplex value "
                        f"{format_rational(values[k])}",
                        where,
                    )
        self.simplices = list(simplices)
        self.values = list(values)

    # -- derived data -----------------------------------------------------

    @property
    def size(self):
        return len(self.simplices)

    @property
    def dimension(self):
        return max(len(s) for s in self.simplices) - 1

    @property
    def vertices(self):
        return tuple(sorted({v for s in self.simplices for v in s}))

    def ordered(self):
        """A Filtration with simplices in canonical filtration order."""
        order = sorted(
            range(len(self.simplices)),
            key=lambda k: canonical_key(self.simplices[k], self.values[k]),
        )
        return Filtration(
            [self.simplices[k] for k in order],
            [self.values[k] for k in order],
        )

    def f_vector(self):
        """counts[k] = number of k-dimensional simplices."""
        counts = [0] * (self.dimension + 1)
        for s in self.simplices:
            counts[len(s) - 1] += 1
        return tuple(counts)

    def __eq__(self, other):
        if not isinstance(other, Filtration):
            return NotImplemented
        return self.ordered().simplices == other.ordered().simplices and self.ordered().values == other.ordered().values

    def __repr__(self):
        return f"Filtration({len(self.simplices)} simplices)"


def explicit(entries, where=None):
    """Build a filtration from (vertices, value_or_None) pairs.

    A value of None means 0.  Faces that are not listed are added with the
    smallest value among the listed simplices that contain them.  A listed
    face may never sit above a listed coface.
    """
    listed = {}
    order = []
    for vertices, value in entries:
        simplex = _normalise(vertices, where)
        if simplex in listed:
            raise InputError(f"simplex {simplex_text(simplex)} is listed twice", where)
        listed[simplex] = Fraction(0) if value is None else Fraction(value)
        order.append(simplex)
    if not order:
        raise InputError("a complex must contain at least one simplex", where)
    for coface in order:
        vg = listed[coface]
        for face in _proper_faces(coface):
            if face in listed and listed[face] > vg:
                raise InputError(
                    f"simplex {simplex_text(face)} has value {format_rational(listed[face])} "
                    f"above its coface {simplex_text(coface)} with value {format_rational(vg)}",
                    where,
                )
    missing = {}
    for coface in order:
        vg = listed[coface]
        for face in _proper_faces(coface):
            if face in listed:
                continue
            known = missing.get(face)
            if known is None or vg < known:
                missing[face] = vg
    simplices = list(order) + list(missing)
    values = [listed[s] for s in order] + [missing[s] for s in missing]
    return Filtration(simplices, values, where)


def lower_star(simplices, vertex_values, where=None):
    """The lower-star filtration: value(simplex) = max value of its vertices.

    Faces that are not listed are added automatically; their value is fixed
    by the same rule, and a face never exceeds a coface because the vertex set
    of the face is a subset of the vertex set of the coface.
    """
    order = []
    seen = set()
    for vertices in simplices:
        simplex = _normalise(vertices, where)
        if simplex in seen:
            raise InputError(f"simplex {simplex_text(simplex)} is listed twice", where)
        seen.add(simplex)
        order.append(simplex)
    if not order:
        raise InputError("a complex must contain at least one simplex", where)
    for simplex in list(order):
        for face in _proper_faces(simplex):
            if face not in seen:
                seen.add(face)
                order.append(face)
    values = []
    for simplex in order:
        best = None
        for v in simplex:
            if v not in vertex_values:
                raise InputError(f"vertex {v} has no value (add a 'value {v} <t>' line)", where)
            w = Fraction(vertex_values[v])
            if best is None or w > best:
                best = w
        values.append(best)
    return Filtration(order, values, where)


def _extend_flag(clique, candidates, adjacency, add, max_dim):
    for i, v in enumerate(candidates):
        grown = clique + [v]
        add(tuple(grown))
        if len(grown) <= max_dim:
            rest = [w for w in candidates[i + 1:] if w in adjacency[v]]
            if rest:
                _extend_flag(grown, rest, adjacency, add, max_dim)


def flag(edges, vertex_weights=None, max_dim=3, where=None):
    """Clique complex of a weighted graph, truncated at dimension max_dim.

    edges are (u, v, weight) with distinct endpoints.  vertex_weights maps a
    vertex to its own weight (default 0).  The value of a simplex is the
    largest weight among its vertices and its edges, so it is 0 only when no
    listed weight is positive.  Isolated vertices come from vertex_weights.
    """
    if isinstance(max_dim, bool) or not isinstance(max_dim, int) or max_dim < 1:
        raise InputError(f"max_dim must be at least 1, got {max_dim!r}", where)
    weights = {}
    edge_weight = {}
    adjacency = {}
    for u, v, w in edges:
        for name, value in (("u", u), ("v", v)):
            if isinstance(value, bool) or not isinstance(value, int) or value < 0:
                raise InputError(f"edge {name} must be a nonnegative integer, got {value!r}", where)
        if u == v:
            raise InputError(f"an edge needs two different vertices, got {u} twice", where)
        a, b = (u, v) if u < v else (v, u)
        if (a, b) in edge_weight:
            raise InputError(f"edge ({a}, {b}) is listed twice", where)
        weight = Fraction(w)
        if weight < 0:
            raise InputError(f"edge ({a}, {b}) has weight {format_rational(weight)}; weights must be nonnegative", where)
        edge_weight[(a, b)] = weight
        adjacency.setdefault(a, set()).add(b)
        adjacency.setdefault(b, set()).add(a)
    for v, w in dict(vertex_weights or {}).items():
        if isinstance(v, bool) or not isinstance(v, int) or v < 0:
            raise InputError(f"vertex {v!r} is not a nonnegative integer", where)
        weight = Fraction(w)
        if weight < 0:
            raise InputError(f"vertex {v} has weight {format_rational(weight)}; weights must be nonnegative", where)
        weights[v] = weight
        adjacency.setdefault(v, set())
    if not adjacency:
        raise InputError("a flag complex needs at least one vertex", where)

    simplices = []
    limit = MAX_FLAG_SIMPLICES

    def add(simplex):
        simplices.append(simplex)
        if len(simplices) > limit:
            raise InputError(
                f"the flag complex has more than {limit} simplices; lower the dimension cap "
                f"or use a sparser graph",
                where,
            )

    for v in sorted(adjacency):
        add((v,))
    for a, b in edge_weight:
        add((a, b))
    if max_dim >= 2:
        for a, b in edge_weight:
            candidates = sorted(x for x in adjacency[a] & adjacency[b] if x > b)
            if candidates:
                _extend_flag([a, b], candidates, adjacency, add, max_dim)

    values = []
    for simplex in simplices:
        best = None
        for v in simplex:
            w = weights.get(v)
            if w is not None and (best is None or w > best):
                best = w
        for i in range(len(simplex)):
            for j in range(i + 1, len(simplex)):
                w = edge_weight[(simplex[i], simplex[j])]
                if best is None or w > best:
                    best = w
        values.append(best if best is not None else Fraction(0))
    return Filtration(simplices, values, where)
