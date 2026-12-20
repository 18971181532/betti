import math
import unittest
from fractions import Fraction

from betti.filtration import explicit, flag, lower_star
from betti.oracle import verify
from betti.reduce import reduce_filtration
from betti.report import cert_persistence
from betti.synth import (
    Lcg,
    point_edges,
    random_points,
    torus_facets,
)


def beta0_at(filtration, t):
    """Independent connected-component count of the sublevel set at t."""
    parent = {}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    count = 0
    for simplex, value in zip(filtration.simplices, filtration.values):
        if value <= t and len(simplex) == 1:
            parent[simplex[0]] = simplex[0]
            count += 1
    for simplex, value in zip(filtration.simplices, filtration.values):
        if value > t or len(simplex) < 2:
            continue
        root = find(simplex[0])
        for other in simplex[1:]:
            other_root = find(other)
            if root != other_root:
                parent[other_root] = root
                count -= 1
    return count


def alternating_betti(counts):
    return sum((-1) ** dim * count for dim, count in counts.items())


def alternating_simplices(filtration, t):
    return sum(
        (-1) ** (len(simplex) - 1)
        for simplex, value in zip(filtration.simplices, filtration.values)
        if value <= t
    )


def reduction_invariants(test_case, filtration, prime):
    reduction = reduce_filtration(filtration, prime)
    n = len(reduction.simplices)
    for j, column in enumerate(reduction.columns_v):
        test_case.assertEqual(column.get(j), 1, (prime, j))
        test_case.assertTrue(all(index <= j for index in column), (prime, j))
    pivots = []
    for j, column in enumerate(reduction.columns_r):
        if column:
            low = max(column)
            test_case.assertLess(low, j)
            pivots.append(low)
            test_case.assertEqual(reduction.columns_r[low], {}, "pivot must be a birth column")
        test_case.assertTrue(all(0 < coeff < prime for coeff in column.values()))
    test_case.assertEqual(len(set(pivots)), len(pivots))
    test_case.assertEqual(len(reduction.infinite), n - 2 * len(pivots))
    for bar in reduction.barcodes:
        test_case.assertTrue(bar.death is None or bar.death > bar.birth)
    test_case.assertEqual(verify(cert_persistence(reduction)), [])
    return reduction


def shuffle_vertices(seed, vertices):
    generator = Lcg(seed)
    permuted = list(vertices)
    for i in range(len(permuted) - 1, 0, -1):
        j = generator.below(i + 1)
        permuted[i], permuted[j] = permuted[j], permuted[i]
    return permuted


class RandomFlagTests(unittest.TestCase):
    def test_random_flag_complexes(self):
        for seed in range(12):
            points = random_points(seed, 4 + seed % 4)
            max_dim = 1 + seed % 3
            filtration = flag(point_edges(points), max_dim=max_dim)
            for prime in (2, 3):
                reduction = reduction_invariants(self, filtration, prime)
                thresholds = sorted(set(reduction.values))
                for t in thresholds:
                    counts = reduction.betti_at(t)
                    self.assertEqual(counts[0], beta0_at(filtration, t), (seed, prime, t))
                    self.assertEqual(
                        alternating_betti(counts),
                        alternating_simplices(filtration, t),
                        (seed, prime, t),
                    )
                    if max_dim == 1:
                        vertices = sum(
                            1
                            for simplex, value in zip(filtration.simplices, filtration.values)
                            if len(simplex) == 1 and value <= t
                        )
                        edges = sum(
                            1
                            for simplex, value in zip(filtration.simplices, filtration.values)
                            if len(simplex) == 2 and value <= t
                        )
                        self.assertEqual(counts[1], edges - vertices + counts[0], (seed, t))
                final = reduction.betti()
                self.assertEqual(
                    alternating_betti(final), reduction.euler_characteristic()
                )
                self.assertEqual(
                    alternating_betti(final),
                    alternating_simplices(filtration, max(reduction.values)),
                )

    def test_betti_zero_is_field_independent(self):
        for seed in range(8):
            filtration = flag(point_edges(random_points(seed, 6)), max_dim=2)
            first = reduce_filtration(filtration, 2).betti()[0]
            for prime in (3, 5, 7):
                self.assertEqual(reduce_filtration(filtration, prime).betti()[0], first)

    def test_zero_one_dim_graphs_match_between_fields(self):
        for seed in range(8):
            generator = Lcg(seed + 100)
            edges = [
                (u, v, Fraction(generator.below(6), 2))
                for u in range(6)
                for v in range(u + 1, 6)
                if generator.below(3)
            ]
            if not edges:
                edges = [(0, 1, Fraction(1))]
            weights = {v: Fraction(generator.below(3), 3) for v in range(6)}
            filtration = flag(edges, vertex_weights=weights, max_dim=1)
            two = reduce_filtration(filtration, 2)
            three = reduce_filtration(filtration, 3)
            self.assertEqual(two.barcodes, three.barcodes, seed)
            for t in sorted(set(filtration.values)):
                counts = two.betti_at(t)
                self.assertEqual(counts[0], beta0_at(filtration, t), (seed, t))
                self.assertEqual(
                    alternating_betti(counts), alternating_simplices(filtration, t), (seed, t)
                )


class ConeAndSkeletonTests(unittest.TestCase):
    def test_flag_cone_over_a_cycle_is_contractible(self):
        for seed in range(6):
            generator = Lcg(seed)
            cycle = [(i, (i + 1) % 5, Fraction(generator.below(5))) for i in range(5)]
            apex = 5
            coned = cycle + [(v, apex, Fraction(0)) for v in range(5)]
            filtration = flag(coned, max_dim=2)
            self.assertEqual(filtration.f_vector(), (6, 10, 5))
            for prime in (2, 3):
                reduction = reduction_invariants(self, filtration, prime)
                self.assertEqual(reduction.betti(), {0: 1, 1: 0, 2: 0}, (seed, prime))
                self.assertEqual(reduction.euler_characteristic(), 1)

    def test_simplicial_cone_over_torus(self):
        torus = explicit([(facet, None) for facet in torus_facets()])
        entries = []
        for simplex in torus.ordered().simplices:
            entries.append((simplex, None))
            entries.append((tuple(sorted(simplex + (7,))), None))
        cone = explicit(entries)
        self.assertEqual(len(cone.simplices), 85)
        self.assertEqual(cone.f_vector(), (8, 28, 35, 14))
        for prime in (2, 3):
            reduction = reduction_invariants(self, cone, prime)
            self.assertEqual(reduction.betti(), {0: 1, 1: 0, 2: 0, 3: 0})
            self.assertEqual(reduction.euler_characteristic(), 1)

    def test_skeleton_of_simplex_has_documented_betti_numbers(self):
        for vertices, dim in ((5, 1), (6, 2), (7, 3)):
            generator = Lcg(vertices)
            edges = [
                (u, v, Fraction(generator.below(4)))
                for u in range(vertices)
                for v in range(u + 1, vertices)
            ]
            filtration = flag(edges, max_dim=dim)
            expected = math.comb(vertices - 1, dim + 1)
            for prime in (2, 3):
                reduction = reduce_filtration(filtration, prime)
                counts = reduction.betti()
                self.assertEqual(counts[dim], expected, (vertices, dim, prime))
                self.assertEqual(sum(counts.values()), 1 + expected)
                self.assertEqual(
                    alternating_betti(counts), reduction.euler_characteristic()
                )


class TorusLowerStarTests(unittest.TestCase):
    def test_random_vertex_heights(self):
        for seed in range(6):
            order = shuffle_vertices(seed, list(range(7)))
            heights = {v: Fraction(order[v], 2) for v in range(7)}
            filtration = lower_star(torus_facets(), heights)
            self.assertEqual(filtration.f_vector(), (7, 21, 14))
            for prime in (2, 3, 5):
                reduction = reduction_invariants(self, filtration, prime)
                self.assertEqual(reduction.betti(), {0: 1, 1: 2, 2: 1}, (seed, prime))
                self.assertEqual(reduction.euler_characteristic(), 0)
                infinite = [bar for bar in reduction.barcodes if bar.death is None]
                self.assertEqual(len(infinite), 4)
                self.assertEqual(sorted(bar.dim for bar in infinite), [0, 1, 1, 2])
                self.assertTrue(all(bar.death is None for bar in reduction.barcodes if bar.dim == 2))
                for t in sorted(set(filtration.values)):
                    counts = reduction.betti_at(t)
                    self.assertEqual(counts[0], beta0_at(filtration, t), (seed, prime, t))
                    self.assertEqual(
                        alternating_betti(counts),
                        alternating_simplices(filtration, t),
                        (seed, prime, t),
                    )

    def test_final_betti_zero_matches_union_find(self):
        for seed in range(5):
            order = shuffle_vertices(seed + 40, list(range(7)))
            heights = {v: Fraction(order[v]) for v in range(7)}
            filtration = lower_star(torus_facets(), heights)
            reduction = reduce_filtration(filtration, 2)
            top = max(filtration.values)
            self.assertEqual(reduction.betti_at(top)[0], beta0_at(filtration, top))
            self.assertEqual(beta0_at(filtration, top), 1)


class RelabelingTests(unittest.TestCase):
    def test_barcodes_are_invariant_under_vertex_relabeling(self):
        for seed in range(5):
            points = random_points(seed, 6)
            edges = point_edges(points)
            base = reduce_filtration(flag(edges, max_dim=2), 2)
            labels = shuffle_vertices(seed + 7, list(range(6)))
            relabeled_edges = [(labels[u], labels[v], w) for u, v, w in edges]
            other = reduce_filtration(flag(relabeled_edges, max_dim=2), 2)
            self.assertEqual(base.barcodes, other.barcodes, seed)
            self.assertEqual(vars_ok(base, other), True)

    def test_relabeling_edges_in_reverse_order(self):
        points = random_points(9, 5)
        edges = point_edges(points)
        base = reduce_filtration(flag(edges, max_dim=2), 3)
        reversed_edges = [(v, u, w) for u, v, w in reversed(edges)]
        other = reduce_filtration(flag(reversed_edges, max_dim=2), 3)
        self.assertEqual(base.barcodes, other.barcodes)
        self.assertEqual(base.betti(), other.betti())


def vars_ok(left, right):
    return left.euler_characteristic() == right.euler_characteristic()


class ExplicitClosureTests(unittest.TestCase):
    def test_explicit_listed_values_match_lower_star_on_meshes(self):
        from betti.synth import grid_facets, grid_heights

        for rows, cols in ((2, 2), (3, 3), (3, 4), (4, 5)):
            facets = grid_facets(rows, cols)
            heights = grid_heights(rows, cols)
            star = lower_star(facets, heights)
            entries = [
                (simplex, max(heights[v] for v in simplex))
                for simplex in star.simplices
            ]
            rebuilt = explicit(entries)
            self.assertEqual(rebuilt, star, (rows, cols))
            reduction = reduce_filtration(rebuilt, 2)
            self.assertEqual(reduction.betti()[0], 1)
            self.assertEqual(
                alternating_betti(reduction.betti()), reduction.euler_characteristic()
            )

    def test_closure_completion_uses_smallest_coface(self):
        facets = [(0, 1, 3), (0, 2, 3)]
        heights = {0: Fraction(0), 1: Fraction(5, 2), 2: Fraction(3, 2), 3: Fraction(1, 2)}
        star = lower_star(facets, heights)
        declared = dict(zip(star.simplices, star.values))
        self.assertEqual(declared[(0, 3)], Fraction(1, 2))
        from_facets = explicit(
            [((0, 1, 3), Fraction(5, 2)), ((0, 2, 3), Fraction(3, 2))]
        )
        table = dict(zip(from_facets.simplices, from_facets.values))
        self.assertEqual(table[(0, 3)], Fraction(3, 2))
        self.assertEqual(table[(0, 1)], Fraction(5, 2))
        self.assertEqual(table[(2,)], Fraction(3, 2))


if __name__ == "__main__":
    unittest.main()
