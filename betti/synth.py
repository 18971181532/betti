"""Deterministic complexes, point clouds and complex-file writers.

No random module: a small linear congruential generator with fixed constants
keeps every generated file identical on every platform and Python version.
"""

from __future__ import annotations

from fractions import Fraction

from .errors import InputError
from .simplex import format_rational

_MASK = (1 << 64) - 1
_MUL = 6364136223846793005
_INC = 1442695040888963407

GEN_KINDS = ("simplex", "sphere", "circle", "torus", "rp2", "grid", "points")


class Lcg:
    """A 64-bit linear congruential generator with a 31-bit output."""

    __slots__ = ("state",)

    def __init__(self, seed):
        self.state = (int(seed) * _MUL + _INC) & _MASK

    def next(self):
        self.state = (self.state * _MUL + _INC) & _MASK
        return self.state >> 33

    def below(self, n):
        if n <= 0:
            raise ValueError("below needs a positive modulus")
        return self.next() % n


# -- triangulated spaces ----------------------------------------------------


def simplex_complex(vertices):
    """Every nonempty subset of 0..vertices-1."""
    if isinstance(vertices, bool) or not isinstance(vertices, int) or not 1 <= vertices <= 6:
        raise InputError(f"simplex needs between 1 and 6 vertices, got {vertices!r}")
    out = []
    for mask in range(1, 1 << vertices):
        out.append(tuple(v for v in range(vertices) if (mask >> v) & 1))
    return out


def sphere_facets(dim):
    """The boundary of a (dim+1)-simplex: all facets of one sphere S^dim."""
    if isinstance(dim, bool) or not isinstance(dim, int) or not 1 <= dim <= 4:
        raise InputError(f"sphere dim must be between 1 and 4, got {dim!r}")
    full = tuple(range(dim + 2))
    return [full[:i] + full[i + 1:] for i in range(dim + 2)]


def cycle_edges(vertices):
    """The edges of a cycle on 0..vertices-1; its clique complex is a circle."""
    if isinstance(vertices, bool) or not isinstance(vertices, int) or not 3 <= vertices <= 100:
        raise InputError(f"circle needs between 3 and 100 vertices, got {vertices!r}")
    return [tuple(sorted((i, (i + 1) % vertices))) for i in range(vertices)]


def torus_facets():
    """The 14 triangles of the 7-vertex torus (vertices Z/7, differences 1, 2, 3)."""
    out = []
    for i in range(7):
        out.append(tuple(sorted((i, (i + 1) % 7, (i + 3) % 7))))
        out.append(tuple(sorted((i, (i + 2) % 7, (i + 3) % 7))))
    return out


def rp2_facets():
    """The 10 triangles of the 6-vertex real projective plane."""
    return [
        (0, 1, 2),
        (0, 1, 3),
        (0, 2, 4),
        (0, 3, 5),
        (0, 4, 5),
        (1, 2, 5),
        (1, 3, 4),
        (1, 4, 5),
        (2, 3, 4),
        (2, 3, 5),
    ]


def grid_facets(rows, cols):
    """A triangulated rectangular grid of rows x cols vertices, two triangles per cell."""
    if isinstance(rows, bool) or not isinstance(rows, int) or not 2 <= rows <= 6:
        raise InputError(f"grid rows must be between 2 and 6, got {rows!r}")
    if isinstance(cols, bool) or not isinstance(cols, int) or not 2 <= cols <= 6:
        raise InputError(f"grid cols must be between 2 and 6, got {cols!r}")
    out = []
    for r in range(rows - 1):
        for c in range(cols - 1):
            a = r * cols + c
            b = a + 1
            d = a + cols
            e = d + 1
            out.append(tuple(sorted((a, b, e))))
            out.append(tuple(sorted((a, d, e))))
    return out


def grid_heights(rows, cols):
    """A fixed rational height for every vertex of a rows x cols grid."""
    return {
        r * cols + c: Fraction((r * 3 + c * 5) % 7, 2)
        for r in range(rows)
        for c in range(cols)
    }


def random_points(seed, count, spread=5):
    """count integer points in [0, spread-1]^2 drawn from the LCG."""
    if isinstance(count, bool) or not isinstance(count, int) or not 2 <= count <= 9:
        raise InputError(f"points must be between 2 and 9, got {count!r}")
    if isinstance(spread, bool) or not isinstance(spread, int) or spread < 2:
        raise InputError(f"spread must be at least 2, got {spread!r}")
    lcg = Lcg(seed)
    return [(lcg.below(spread), lcg.below(spread)) for _ in range(count)]


def point_edges(points):
    """Complete graph on the points, weighted by squared Euclidean distance."""
    edges = []
    for i in range(len(points)):
        for j in range(i + 1, len(points)):
            dx = points[i][0] - points[j][0]
            dy = points[i][1] - points[j][1]
            edges.append((i, j, dx * dx + dy * dy))
    return edges


# -- text writers -----------------------------------------------------------


def explicit_text(simplices, values=None):
    lines = []
    for k, simplex in enumerate(simplices):
        row = " ".join(str(v) for v in simplex)
        if values is not None:
            row += f" @ {format_rational(values[k])}"
        lines.append(row)
    return "\n".join(lines) + "\n"


def star_text(facets, heights):
    lines = ["star"]
    for v in sorted(heights):
        lines.append(f"value {v} {format_rational(heights[v])}")
    for simplex in facets:
        lines.append(" ".join(str(v) for v in simplex))
    return "\n".join(lines) + "\n"


def flag_text(edges):
    lines = ["flag"]
    for a, b, w in sorted(edges, key=lambda item: (min(item[0], item[1]), max(item[0], item[1]))):
        lines.append(f"edge {min(a, b)} {max(a, b)} {format_rational(Fraction(w))}")
    return "\n".join(lines) + "\n"


def generate(kind, vertices=4, dim=2, rows=3, cols=3, seed=1, points=6):
    """Text of a generated complex file for the given kind."""
    if kind == "simplex":
        return explicit_text(simplex_complex(vertices))
    if kind == "sphere":
        return explicit_text(sphere_facets(dim))
    if kind == "circle":
        return explicit_text(cycle_edges(vertices))
    if kind == "torus":
        return explicit_text(torus_facets())
    if kind == "rp2":
        return explicit_text(rp2_facets())
    if kind == "grid":
        return star_text(grid_facets(rows, cols), grid_heights(rows, cols))
    if kind == "points":
        return flag_text(point_edges(random_points(seed, points)))
    raise InputError(f"unknown kind {kind!r}; expected one of {', '.join(GEN_KINDS)}")
