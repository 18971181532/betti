"""The demo: seven claims, each computed and checked when betti demo runs.

Nothing here is taken on faith.  Every claim is asserted against an actual
computation, and every certificate produced is handed to the independent
oracle; the last claim tampers with a certificate on purpose to show the
oracle noticing.
"""

from __future__ import annotations

import copy
from fractions import Fraction

from .errors import InternalError
from .filtration import explicit, flag, lower_star
from .oracle import verify
from .reduce import bar_text, reduce_filtration
from .report import cert_persistence
from .synth import (
    grid_facets,
    grid_heights,
    point_edges,
    random_points,
    rp2_facets,
    sphere_facets,
    torus_facets,
)


def _must(condition, message):
    if not condition:
        raise InternalError(f"demo claim failed: {message}")


def _infinite_betti(reduction):
    return tuple(reduction.betti()[dim] for dim in range(reduction.max_dim + 1))


def _claim_torus():
    filtration = explicit([(facet, None) for facet in torus_facets()])
    _must(filtration.f_vector() == (7, 21, 14), "torus f-vector")
    over_two = reduce_filtration(filtration, 2)
    over_three = reduce_filtration(filtration, 3)
    _must(_infinite_betti(over_two) == (1, 2, 1), "torus Betti over F_2")
    _must(_infinite_betti(over_three) == (1, 2, 1), "torus Betti over F_3")
    _must(over_two.euler_characteristic() == 0, "torus Euler characteristic")
    _must(verify(cert_persistence(over_two)) == [], "torus certificate over F_2")
    _must(verify(cert_persistence(over_three)) == [], "torus certificate over F_3")
    return [
        "torus (7 vertices, 21 edges, 14 triangles): H_0 = 1, H_1 = 2, H_2 = 1 over F_2 "
        "and over F_3; Euler characteristic 0 = 1 - 2 + 1; both certificates verified"
    ]


def _claim_projective_plane():
    filtration = explicit([(facet, None) for facet in rp2_facets()])
    _must(filtration.f_vector() == (6, 15, 10), "RP^2 f-vector")
    over_two = reduce_filtration(filtration, 2)
    over_three = reduce_filtration(filtration, 3)
    _must(_infinite_betti(over_two) == (1, 1, 1), "RP^2 Betti over F_2")
    _must(_infinite_betti(over_three) == (1, 0, 0), "RP^2 Betti over F_3")
    _must(over_two.euler_characteristic() == 1, "RP^2 Euler characteristic")
    _must(verify(cert_persistence(over_two)) == [], "RP^2 certificate over F_2")
    _must(verify(cert_persistence(over_three)) == [], "RP^2 certificate over F_3")
    return [
        "real projective plane (6 vertices, 15 edges, 10 triangles): over F_2 the Betti "
        "numbers are 1, 1, 1, but over F_3 they are 1, 0, 0; the 2-torsion of H_1 is only "
        "visible in characteristic 2; both certificates verified"
    ]


def _claim_spheres():
    seen = []
    for dim in range(1, 5):
        filtration = explicit([(facet, None) for facet in sphere_facets(dim)])
        reduction = reduce_filtration(filtration, 2)
        betti = reduction.betti()
        nonzero = sorted(dim_ for dim_, rank in betti.items() if rank)
        _must(nonzero == sorted({0, dim}), f"sphere S^{dim} Betti numbers")
        _must(betti[0] == 1 and betti[dim] == 1, f"sphere S^{dim} ranks")
        _must(reduction.euler_characteristic() == 1 + (-1) ** dim, f"sphere S^{dim} Euler")
        _must(verify(cert_persistence(reduction)) == [], f"sphere S^{dim} certificate")
        seen.append(f"S^{dim}: {len(reduction.simplices)} simplices, Euler {1 + (-1) ** dim}")
    _must(len(seen) == 4, "sphere count")
    return [
        "boundaries of simplices (spheres S^1 to S^4): Betti numbers are 1 at dimensions 0 "
        "and d only, Euler characteristic 1 + (-1)^d; all 4 certificates verified; "
        + "; ".join(seen)
    ]


def _claim_filtered_triangle():
    entries = [
        ((0,), Fraction(0)),
        ((1,), Fraction(0)),
        ((2,), Fraction(0)),
        ((0, 1), Fraction(1)),
        ((1, 2), Fraction(1)),
        ((0, 2), Fraction(1)),
        ((0, 1, 2), Fraction(2)),
    ]
    reduction = reduce_filtration(explicit(entries), 2)
    bars = [(bar.dim, bar_text(bar)) for bar in reduction.barcodes]
    _must(
        bars
        == [
            (0, "[0, 1)"),
            (0, "[0, 1)"),
            (0, "[0, inf)"),
            (1, "[1, 2)"),
        ],
        "filtered triangle barcodes",
    )
    for t, expected in (
        (Fraction(1, 2), (3, 0, 0)),
        (Fraction(3, 2), (1, 1, 0)),
        (Fraction(5, 2), (1, 0, 0)),
    ):
        counts = reduction.betti_at(t)
        _must(tuple(counts[d] for d in (0, 1, 2)) == expected, f"filtered triangle at {t}")
    _must(verify(cert_persistence(reduction)) == [], "filtered triangle certificate")
    return [
        "filtered triangle (vertices at 0, edges at 1, face at 2): H_0 bars [0, 1), [0, 1), "
        "[0, inf) and H_1 bar [1, 2); Betti numbers at t = 1/2, 3/2, 5/2 are (3, 0, 0), "
        "(1, 1, 0), (1, 0, 0); certificate verified"
    ]


def _claim_weighted_flag():
    edges = [(0, 1, 1), (1, 2, 2), (2, 3, 3), (0, 3, 4), (0, 2, 5)]
    filtration = flag(edges, max_dim=2)
    _must(filtration.f_vector() == (4, 5, 2), "flag f-vector")
    reduction = reduce_filtration(filtration, 2)
    bars = [(bar.dim, bar_text(bar)) for bar in reduction.barcodes]
    _must(
        bars
        == [
            (0, "[0, 1)"),
            (0, "[0, 2)"),
            (0, "[0, 3)"),
            (0, "[0, inf)"),
            (1, "[4, 5)"),
        ],
        "weighted flag barcodes",
    )
    _must(reduction.betti_at(Fraction(9, 2)) == {0: 1, 1: 1, 2: 0}, "flag at 9/2")
    _must(verify(cert_persistence(reduction)) == [], "weighted flag certificate")
    return [
        "weighted 4-cycle with one diagonal (flag format): H_0 bars [0, 1), [0, 2), [0, 3), "
        "[0, inf); the H_1 bar [4, 5) is born when the cycle closes and dies when the "
        "diagonal fills it; certificate verified"
    ]


def _claim_lower_star_grid():
    filtration = lower_star(grid_facets(3, 4), grid_heights(3, 4))
    reduction = reduce_filtration(filtration, 2)
    _must(len(filtration.simplices) == 47, "grid simplex count")
    _must(filtration.f_vector() == (12, 23, 12), "grid f-vector")
    one_bars = [bar_text(bar) for bar in reduction.barcodes if bar.dim == 1]
    _must(one_bars == ["[5/2, 3)"], "grid H_1 bars")
    _must(_infinite_betti(reduction) == (1, 0, 0), "grid Betti numbers")
    _must(reduction.euler_characteristic() == 1, "grid Euler characteristic")
    _must(reduction.betti_at(Fraction(3, 2)) == {0: 2, 1: 0, 2: 0}, "grid at 3/2")
    _must(verify(cert_persistence(reduction)) == [], "grid certificate")
    return [
        "lower-star 3 x 4 grid (12 vertices, 47 simplices): the single H_1 bar is [5/2, 3); "
        "final Betti numbers are (1, 0, 0), Euler characteristic 1, and the sublevel set at "
        "t = 3/2 has H_0 = 2; certificate verified"
    ]


def _claim_points_and_tampering():
    filtration = flag(point_edges(random_points(11, 6)), max_dim=2)
    _must(filtration.f_vector() == (6, 15, 20), "point cloud f-vector")
    reduction = reduce_filtration(filtration, 2)
    certificate = cert_persistence(reduction)
    _must(verify(certificate) == [], "point cloud certificate")
    _must(_infinite_betti(reduction) == (1, 0, 10), "point cloud Betti numbers")
    _must(all(bar.death is None or bar.death > bar.birth for bar in reduction.barcodes), "bar lengths")

    thresholds = sorted(set(reduction.values))
    for t in thresholds:
        counts = reduction.betti_at(t)
        betti_alternating = sum((-1) ** dim * counts[dim] for dim in counts)
        simplex_alternating = sum(
            (-1) ** (len(simplex) - 1)
            for simplex, value in zip(reduction.simplices, reduction.values)
            if value <= t
        )
        _must(betti_alternating == simplex_alternating, f"Euler-Poincare at {t}")

    tampered = copy.deepcopy(certificate)
    column_index = 0
    entry_index = 0
    for j, column in enumerate(tampered["reduce"]):
        if column["r"]:
            column_index = j
            entry_index = column["r"][0][0]
            column["r"][0] = [entry_index, 2]
            break
    _must(column_index > 0, "found a column to tamper with")
    problems = verify(tampered)
    first_problem = (
        f"reduce[{column_index}].r has coefficient 2 at index {entry_index}, "
        f"not reduced modulo 2"
    )
    _must(len(problems) >= 1 and problems[0] == first_problem, "tampered coefficient problem")

    tampered = copy.deepcopy(certificate)
    tampered["barcodes"][0]["bars"][0][1] = "17"
    problems = verify(tampered)
    _must(
        problems
        == [
            "dimension 0: the reduction gives bar [0, 1), which the certificate omits",
            "dimension 0: certificate bar [0, 17) is not produced by the reduction",
        ],
        "tampered barcode problems",
    )
    return [
        "six seeded points (seed 11, flag complex, 41 simplices): Betti numbers (1, 0, 10) "
        f"and Euler-Poincare at all {len(thresholds)} distinct thresholds; certificate verified",
        f"tampering: setting a witness coefficient to 2 is caught as \"{first_problem}\"; "
        "claiming death 17 for the H_0 bar [0, 1) is caught because the reduction gives "
        "bar [0, 1) and no bar [0, 17)",
    ]


def run_demo():
    claims = [
        _claim_torus,
        _claim_projective_plane,
        _claim_spheres,
        _claim_filtered_triangle,
        _claim_weighted_flag,
        _claim_lower_star_grid,
        _claim_points_and_tampering,
    ]
    lines = []
    for number, claim in enumerate(claims, 1):
        for line in claim():
            lines.append(f"[{number}/7] {line}")
    _must(len(claims) == 7, "seven claims")
    lines.append("all 7 claims hold")
    return lines
