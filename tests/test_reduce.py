import unittest
from fractions import Fraction

from betti.errors import InputError
from betti.filtration import explicit, flag, lower_star
from betti.reduce import Bar, bar_text, reduce_filtration
from betti.synth import (
    cycle_edges,
    grid_facets,
    grid_heights,
    rp2_facets,
    sphere_facets,
    torus_facets,
)


def simplicial(facets):
    return explicit([(facet, None) for facet in facets])


def bars_of(reduction):
    return [(bar.dim, bar_text(bar)) for bar in reduction.barcodes]


def infinite_betti(reduction):
    counts = reduction.betti()
    return tuple(counts[dim] for dim in range(reduction.max_dim + 1))


TRIANGLE = explicit(
    [
        ((0,), Fraction(0)),
        ((1,), Fraction(0)),
        ((2,), Fraction(0)),
        ((0, 1), Fraction(1)),
        ((1, 2), Fraction(1)),
        ((0, 2), Fraction(1)),
        ((0, 1, 2), Fraction(2)),
    ]
)


class BarTests(unittest.TestCase):
    def test_bar_text_finite(self):
        self.assertEqual(bar_text(Bar(1, Fraction(1), Fraction(2))), "[1, 2)")
        self.assertEqual(bar_text(Bar(0, Fraction(-1, 2), Fraction(3, 2))), "[-1/2, 3/2)")

    def test_bar_text_infinite(self):
        self.assertEqual(bar_text(Bar(2, Fraction(0), None)), "[0, inf)")

    def test_bar_is_frozen(self):
        bar = Bar(0, Fraction(0), None)
        with self.assertRaises(Exception):
            bar.dim = 1


class TriangleTests(unittest.TestCase):
    def test_barcodes(self):
        reduction = reduce_filtration(TRIANGLE)
        self.assertEqual(
            bars_of(reduction),
            [(0, "[0, 1)"), (0, "[0, 1)"), (0, "[0, inf)"), (1, "[1, 2)")],
        )

    def test_shape(self):
        reduction = reduce_filtration(TRIANGLE)
        self.assertEqual(reduction.size, 7)
        self.assertEqual(reduction.max_dim, 2)
        self.assertEqual(reduction.vertices, (0, 1, 2))
        self.assertEqual(reduction.dimensions, [0, 0, 0, 1, 1, 1, 2])
        self.assertEqual(reduction.prime, 2)

    def test_pairs_and_infinite(self):
        reduction = reduce_filtration(TRIANGLE)
        self.assertEqual(reduction.pairs, [(1, 3), (2, 4), (5, 6)])
        self.assertEqual(reduction.infinite, [0])

    def test_columns_v_are_unit_upper_triangular(self):
        reduction = reduce_filtration(TRIANGLE)
        for j, column in enumerate(reduction.columns_v):
            self.assertEqual(column.get(j), 1)
            self.assertTrue(all(index <= j for index in column))

    def test_columns_r_lows_match_pairs(self):
        reduction = reduce_filtration(TRIANGLE)
        lows = [(max(column), j) for j, column in enumerate(reduction.columns_r) if column]
        self.assertEqual(lows, reduction.pairs)

    def test_betti_in_the_limit(self):
        reduction = reduce_filtration(TRIANGLE)
        self.assertEqual(reduction.betti(), {0: 1, 1: 0, 2: 0})

    def test_betti_at_thresholds(self):
        reduction = reduce_filtration(TRIANGLE)
        self.assertEqual(reduction.betti_at(-1), {0: 0, 1: 0, 2: 0})
        self.assertEqual(reduction.betti_at(0), {0: 3, 1: 0, 2: 0})
        self.assertEqual(reduction.betti_at(Fraction(1, 2)), {0: 3, 1: 0, 2: 0})
        self.assertEqual(reduction.betti_at(1), {0: 1, 1: 1, 2: 0})
        self.assertEqual(reduction.betti_at(Fraction(3, 2)), {0: 1, 1: 1, 2: 0})
        self.assertEqual(reduction.betti_at(2), {0: 1, 1: 0, 2: 0})
        self.assertEqual(reduction.betti_at(99), {0: 1, 1: 0, 2: 0})

    def test_euler_characteristic(self):
        self.assertEqual(reduce_filtration(TRIANGLE).euler_characteristic(), 1)

    def test_bars_by_dim(self):
        table = reduce_filtration(TRIANGLE).bars_by_dim()
        self.assertEqual(sorted(table), [0, 1, 2])
        self.assertEqual(len(table[0]), 3)
        self.assertEqual(len(table[1]), 1)
        self.assertEqual(table[2], [])

    def test_over_three_identical(self):
        reduction = reduce_filtration(TRIANGLE, 3)
        self.assertEqual(bars_of(reduction), bars_of(reduce_filtration(TRIANGLE, 2)))


class EdgeCoefficientTests(unittest.TestCase):
    def test_minus_one_is_two_mod_three(self):
        filtration = explicit([((0,), Fraction(0)), ((1,), Fraction(0)), ((0, 1), Fraction(0))])
        reduction = reduce_filtration(filtration, 3)
        self.assertEqual(reduction.columns_r, [{}, {}, {0: 2, 1: 1}])
        self.assertEqual(reduction.columns_v, [{0: 1}, {1: 1}, {2: 1}])

    def test_sign_alternates_over_larger_field(self):
        filtration = explicit([((0, 1, 2), Fraction(0))])
        reduction = reduce_filtration(filtration, 5)
        ordered = filtration.ordered()
        edge_positions = {s: i for i, s in enumerate(ordered.simplices)}
        triangle = edge_positions[(0, 1, 2)]
        column = reduction.columns_r[triangle]
        self.assertEqual(
            column,
            {
                edge_positions[(1, 2)]: 1,
                edge_positions[(0, 2)]: 4,
                edge_positions[(0, 1)]: 1,
            },
        )

    def test_zero_length_bars_are_omitted(self):
        filtration = explicit([((0, 1, 2), Fraction(0))])
        reduction = reduce_filtration(filtration)
        self.assertEqual(bars_of(reduction), [(0, "[0, inf)")])
        self.assertEqual(reduction.betti(), {0: 1, 1: 0, 2: 0})
        self.assertEqual(len(reduction.pairs), 3)


class KnownSpaceTests(unittest.TestCase):
    def test_torus(self):
        filtration = simplicial(torus_facets())
        self.assertEqual(filtration.f_vector(), (7, 21, 14))
        for prime in (2, 3, 5):
            reduction = reduce_filtration(filtration, prime)
            self.assertEqual(infinite_betti(reduction), (1, 2, 1), prime)
            self.assertEqual(reduction.euler_characteristic(), 0)
            self.assertEqual(
                bars_of(reduction),
                [
                    (0, "[0, inf)"),
                    (1, "[0, inf)"),
                    (1, "[0, inf)"),
                    (2, "[0, inf)"),
                ],
            )

    def test_projective_plane_characteristic_two(self):
        filtration = simplicial(rp2_facets())
        self.assertEqual(filtration.f_vector(), (6, 15, 10))
        reduction = reduce_filtration(filtration, 2)
        self.assertEqual(infinite_betti(reduction), (1, 1, 1))
        self.assertEqual(reduction.betti(), {0: 1, 1: 1, 2: 1})
        self.assertEqual(reduction.euler_characteristic(), 1)

    def test_projective_plane_odd_characteristic(self):
        filtration = simplicial(rp2_facets())
        for prime in (3, 5, 7):
            reduction = reduce_filtration(filtration, prime)
            self.assertEqual(infinite_betti(reduction), (1, 0, 0), prime)
            self.assertEqual(bars_of(reduction), [(0, "[0, inf)")])

    def test_spheres(self):
        expected_simplices = {1: 6, 2: 14, 3: 30, 4: 62}
        for dim in range(1, 5):
            filtration = simplicial(sphere_facets(dim))
            reduction = reduce_filtration(filtration, 2)
            self.assertEqual(reduction.size, expected_simplices[dim], dim)
            self.assertEqual(infinite_betti(reduction)[0], 1)
            self.assertEqual(infinite_betti(reduction)[dim], 1)
            self.assertEqual(sum(infinite_betti(reduction)), 2)
            self.assertEqual(reduction.euler_characteristic(), 1 + (-1) ** dim)
            self.assertEqual(
                bars_of(reduction), [(0, "[0, inf)"), (dim, "[0, inf)")], dim
            )

    def test_cycles(self):
        for n in (3, 4, 5, 9):
            filtration = explicit([(edge, None) for edge in cycle_edges(n)])
            self.assertEqual(filtration.f_vector(), (n, n))
            for prime in (2, 3):
                reduction = reduce_filtration(filtration, prime)
                self.assertEqual(infinite_betti(reduction), (1, 1), (n, prime))
                self.assertEqual(reduction.euler_characteristic(), 0)

    def test_tree_has_no_cycles(self):
        filtration = explicit([((0, 1), None), ((1, 2), None), ((2, 3), None)])
        reduction = reduce_filtration(filtration)
        self.assertEqual(infinite_betti(reduction), (1, 0))
        self.assertEqual(bars_of(reduction), [(0, "[0, inf)")])


class FlagAndLowerStarTests(unittest.TestCase):
    def test_weighted_flag_barcodes(self):
        filtration = flag([(0, 1, 1), (1, 2, 2), (2, 3, 3), (0, 3, 4), (0, 2, 5)], max_dim=2)
        self.assertEqual(filtration.f_vector(), (4, 5, 2))
        for prime in (2, 3, 5):
            reduction = reduce_filtration(filtration, prime)
            self.assertEqual(
                bars_of(reduction),
                [(0, "[0, 1)"), (0, "[0, 2)"), (0, "[0, 3)"), (0, "[0, inf)"), (1, "[4, 5)")],
                prime,
            )
            self.assertEqual(reduction.betti_at(Fraction(9, 2)), {0: 1, 1: 1, 2: 0})
            self.assertEqual(reduction.betti_at(5), {0: 1, 1: 0, 2: 0})

    def test_flag_truncation_changes_top_homology(self):
        edges = [(0, 1, 1), (1, 2, 1), (0, 2, 1), (0, 3, 1), (1, 3, 1), (2, 3, 1)]
        boundary = reduce_filtration(flag(edges, max_dim=2), 2)
        self.assertEqual(infinite_betti(boundary), (1, 0, 1))
        skeleton = reduce_filtration(flag(edges, max_dim=1), 2)
        self.assertEqual(infinite_betti(skeleton), (1, 3))
        self.assertEqual(
            bars_of(skeleton),
            [
                (0, "[0, 1)"),
                (0, "[0, 1)"),
                (0, "[0, 1)"),
                (0, "[0, inf)"),
                (1, "[1, inf)"),
                (1, "[1, inf)"),
                (1, "[1, inf)"),
            ],
        )

    def test_lower_star_grid(self):
        filtration = lower_star(grid_facets(3, 4), grid_heights(3, 4))
        reduction = reduce_filtration(filtration, 2)
        self.assertEqual(filtration.f_vector(), (12, 23, 12))
        self.assertEqual(infinite_betti(reduction), (1, 0, 0))
        self.assertEqual(reduction.euler_characteristic(), 1)
        self.assertEqual(
            bars_of(reduction),
            [(0, "[0, 1)"), (0, "[0, inf)"), (0, "[1/2, 2)"), (1, "[5/2, 3)")],
        )
        self.assertEqual(reduction.betti_at(Fraction(1, 2)), {0: 3, 1: 0, 2: 0})
        self.assertEqual(reduction.betti_at(Fraction(3, 2)), {0: 2, 1: 0, 2: 0})
        self.assertEqual(reduction.betti_at(Fraction(5, 2)), {0: 1, 1: 1, 2: 0})
        self.assertEqual(reduction.betti_at(3), {0: 1, 1: 0, 2: 0})

    def test_cone_over_a_cycle_is_contractible(self):
        edges = [(0, 1, 1), (1, 2, 2), (2, 3, 3), (3, 0, 4), (4, 0, 0), (4, 1, 0), (4, 2, 0), (4, 3, 0)]
        reduction = reduce_filtration(flag(edges, max_dim=2), 2)
        self.assertEqual(infinite_betti(reduction), (1, 0, 0))
        self.assertEqual(reduction.euler_characteristic(), 1)


class OrderingAndInputTests(unittest.TestCase):
    def test_equivalent_filtrations_reduce_identically(self):
        first = explicit(
            [
                ((0, 1, 2), Fraction(2)),
                ((0, 1), Fraction(1)),
                ((1, 2), Fraction(1)),
                ((0, 2), Fraction(1)),
                ((0,), Fraction(0)),
                ((1,), Fraction(0)),
                ((2,), Fraction(0)),
            ]
        )
        second = explicit(
            [
                ((2,), Fraction(0)),
                ((0, 1, 2), Fraction(2)),
                ((1, 0), Fraction(1)),
                ((0,), Fraction(0)),
                ((2, 1), Fraction(1)),
                ((1,), Fraction(0)),
                ((2, 0), Fraction(1)),
            ]
        )
        left = reduce_filtration(first)
        right = reduce_filtration(second)
        self.assertEqual(left.simplices, right.simplices)
        self.assertEqual(left.values, right.values)
        self.assertEqual(left.columns_r, right.columns_r)
        self.assertEqual(left.columns_v, right.columns_v)
        self.assertEqual(left.barcodes, right.barcodes)

    def test_reduction_does_not_modify_input(self):
        before = (list(TRIANGLE.simplices), list(TRIANGLE.values))
        reduce_filtration(TRIANGLE)
        self.assertEqual((TRIANGLE.simplices, TRIANGLE.values), before)
        self.assertEqual(TRIANGLE.simplices[0], (0,))

    def test_bad_primes(self):
        for bad in (0, 1, 4, 9, -3, True, "2", 2.0, None):
            with self.assertRaises(InputError) as ctx:
                reduce_filtration(TRIANGLE, bad)
            self.assertIn("the coefficient prime must be a prime number", str(ctx.exception))

    def test_large_prime(self):
        reduction = reduce_filtration(simplicial(torus_facets()), 1000003)
        self.assertEqual(infinite_betti(reduction), (1, 2, 1))

    def test_filtration_value_types(self):
        filtration = explicit([((0, 1), None)])
        reduction = reduce_filtration(filtration)
        self.assertTrue(all(isinstance(value, Fraction) for value in reduction.values))


if __name__ == "__main__":
    unittest.main()
