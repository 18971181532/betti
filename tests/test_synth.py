import unittest
from fractions import Fraction

from betti.errors import InputError
from betti.filtration import explicit, flag, lower_star
from betti.parse import parse_filtration
from betti.synth import (
    GEN_KINDS,
    Lcg,
    cycle_edges,
    explicit_text,
    flag_text,
    generate,
    grid_facets,
    grid_heights,
    point_edges,
    random_points,
    rp2_facets,
    simplex_complex,
    sphere_facets,
    star_text,
    torus_facets,
)


class LcgTests(unittest.TestCase):
    def test_first_outputs(self):
        generator = Lcg(1)
        self.assertEqual(
            [generator.next() for _ in range(5)],
            [1093944153, 1392341196, 822192870, 1708211034, 1074839795],
        )

    def test_other_seed(self):
        generator = Lcg(7)
        self.assertEqual(
            [generator.next() for _ in range(5)],
            [2052263231, 1946856753, 585718673, 572045545, 297257219],
        )

    def test_deterministic(self):
        self.assertEqual([Lcg(42).next() for _ in range(3)], [Lcg(42).next() for _ in range(3)])
        self.assertNotEqual(Lcg(1).next(), Lcg(2).next())

    def test_below(self):
        generator = Lcg(1)
        values = [generator.below(5) for _ in range(6)]
        self.assertEqual(values, [3, 1, 0, 4, 0, 0])
        self.assertTrue(all(0 <= value < 5 for value in values))

    def test_below_bad_modulus(self):
        with self.assertRaises(ValueError):
            Lcg(1).below(0)

    def test_outputs_fit_31_bits(self):
        generator = Lcg(99)
        for _ in range(50):
            self.assertTrue(0 <= generator.next() < 2 ** 31)

    def test_fractional_and_negative_seeds(self):
        self.assertEqual(Lcg(-5).next(), Lcg(-5).next())
        self.not_equal = Lcg(-5).next() != Lcg(5).next()
        self.assertTrue(self.not_equal)


class BuilderTests(unittest.TestCase):
    def test_simplex_complex(self):
        self.assertEqual(simplex_complex(1), [(0,)])
        simplices = simplex_complex(3)
        self.assertEqual(len(simplices), 7)
        self.assertEqual(simplices[0], (0,))
        self.assertEqual(simplices[-1], (0, 1, 2))

    def test_simplex_bounds(self):
        for bad in (0, 7, -1, True, "3", 2.0):
            with self.assertRaises(InputError) as ctx:
                simplex_complex(bad)
            self.assertIn("simplex needs between 1 and 6 vertices", str(ctx.exception))

    def test_sphere_facets(self):
        self.assertEqual(sphere_facets(1), [(1, 2), (0, 2), (0, 1)])
        self.assertEqual(len(sphere_facets(2)), 4)
        self.assertEqual(sphere_facets(2)[0], (1, 2, 3))
        self.assertEqual(len(sphere_facets(4)), 6)

    def test_sphere_bounds(self):
        for bad in (0, 5, -2, False, "2"):
            with self.assertRaises(InputError) as ctx:
                sphere_facets(bad)
            self.assertIn("sphere dim must be between 1 and 4", str(ctx.exception))

    def test_cycle_edges(self):
        self.assertEqual(cycle_edges(3), [(0, 1), (1, 2), (0, 2)])
        self.assertEqual(cycle_edges(5)[-1], (0, 4))
        self.assertEqual(len(cycle_edges(100)), 100)

    def test_cycle_bounds(self):
        for bad in (2, 101, 0, True, "4"):
            with self.assertRaises(InputError) as ctx:
                cycle_edges(bad)
            self.assertIn("circle needs between 3 and 100 vertices", str(ctx.exception))

    def test_torus_facets(self):
        facets = torus_facets()
        self.assertEqual(len(facets), 14)
        self.assertEqual(len(set(facets)), 14)
        self.assertEqual(facets[0], (0, 1, 3))
        self.assertEqual(facets[1], (0, 2, 3))
        self.assertTrue(all(len(facet) == 3 and list(facet) == sorted(facet) for facet in facets))
        edges = {tuple(sorted(pair)) for facet in facets for pair in ((facet[0], facet[1]), (facet[0], facet[2]), (facet[1], facet[2]))}
        self.assertEqual(len(edges), 21)

    def test_rp2_facets(self):
        facets = rp2_facets()
        self.assertEqual(len(facets), 10)
        self.assertEqual(len(set(facets)), 10)
        self.assertTrue(all(list(facet) == sorted(facet) and len(set(facet)) == 3 for facet in facets))
        edges = {tuple(sorted(pair)) for facet in facets for pair in ((facet[0], facet[1]), (facet[0], facet[2]), (facet[1], facet[2]))}
        self.assertEqual(len(edges), 15)

    def test_grid_facets(self):
        self.assertEqual(len(grid_facets(2, 2)), 2)
        self.assertEqual(len(grid_facets(3, 4)), 12)
        self.assertEqual(len(grid_facets(6, 6)), 50)
        self.assertEqual(grid_facets(2, 2), [(0, 1, 3), (0, 2, 3)])
        self.assertEqual(sorted({v for facet in grid_facets(3, 4) for v in facet}), list(range(12)))

    def test_grid_bounds(self):
        for rows, cols in ((1, 3), (7, 3), (3, 1), (3, 7), (True, 3), (3, "2")):
            with self.assertRaises(InputError) as ctx:
                grid_facets(rows, cols)
            self.assertIn("grid", str(ctx.exception))

    def test_grid_heights(self):
        self.assertEqual(
            grid_heights(2, 2),
            {0: Fraction(0), 1: Fraction(5, 2), 2: Fraction(3, 2), 3: Fraction(1, 2)},
        )
        heights = grid_heights(3, 4)
        self.assertEqual(len(heights), 12)
        self.assertEqual(heights[6], Fraction(3))

    def test_random_points(self):
        self.assertEqual(random_points(1, 6), [(3, 1), (0, 4), (0, 0), (2, 4), (1, 3), (2, 2)])
        self.assertEqual(random_points(11, 6), [(1, 3), (3, 4), (3, 3), (2, 0), (3, 0), (2, 3)])
        self.assertEqual(random_points(3, 4, spread=3), [(1, 2), (1, 0), (2, 1), (2, 2)])

    def test_random_points_bounds(self):
        for count in (1, 10, 0, True):
            with self.assertRaises(InputError) as ctx:
                random_points(1, count)
            self.assertIn("points must be between 2 and 9", str(ctx.exception))
        for spread in (1, 0, True):
            with self.assertRaises(InputError) as ctx:
                random_points(1, 3, spread=spread)
            self.assertIn("spread must be at least 2", str(ctx.exception))

    def test_point_edges(self):
        edges = point_edges([(0, 0), (3, 4), (0, 4)])
        self.assertEqual(edges, [(0, 1, 25), (0, 2, 16), (1, 2, 9)])


class GenerateTests(unittest.TestCase):
    def test_kinds_tuple(self):
        self.assertEqual(GEN_KINDS, ("simplex", "sphere", "circle", "torus", "rp2", "grid", "points"))

    def test_simplex_round_trip(self):
        text = generate("simplex", vertices=4)
        self.assertEqual(text, explicit_text(simplex_complex(4)))
        filtration = parse_filtration(text)
        self.assertEqual(filtration, explicit([(simplex, None) for simplex in simplex_complex(4)]))

    def test_sphere_round_trip(self):
        filtration = parse_filtration(generate("sphere", dim=2))
        self.assertEqual(filtration, explicit([(facet, None) for facet in sphere_facets(2)]))
        self.assertEqual(filtration.f_vector(), (4, 6, 4))

    def test_circle_round_trip(self):
        filtration = parse_filtration(generate("circle", vertices=5))
        self.assertEqual(filtration.f_vector(), (5, 5))
        self.assertEqual(filtration, explicit([(edge, None) for edge in cycle_edges(5)]))

    def test_torus_round_trip(self):
        text = generate("torus")
        filtration = parse_filtration(text)
        self.assertEqual(filtration, explicit([(facet, None) for facet in torus_facets()]))
        self.assertEqual(filtration.f_vector(), (7, 21, 14))
        self.assertEqual(text.splitlines()[0], "0 1 3")

    def test_rp2_round_trip(self):
        filtration = parse_filtration(generate("rp2"))
        self.assertEqual(filtration, explicit([(facet, None) for facet in rp2_facets()]))
        self.assertEqual(filtration.f_vector(), (6, 15, 10))

    def test_grid_round_trip(self):
        text = generate("grid", rows=2, cols=2)
        self.assertEqual(text, star_text(grid_facets(2, 2), grid_heights(2, 2)))
        filtration = parse_filtration(text)
        self.assertEqual(filtration, lower_star(grid_facets(2, 2), grid_heights(2, 2)))
        self.assertEqual(filtration.f_vector(), (4, 5, 2))

    def test_points_round_trip(self):
        text = generate("points", seed=3, points=3)
        self.assertEqual(text, flag_text(point_edges(random_points(3, 3))))
        self.assertEqual(
            text,
            "flag\nedge 0 1 16\nedge 0 2 0\nedge 1 2 16\n",
        )
        filtration = parse_filtration(text, max_dim=2)
        self.assertEqual(
            filtration, flag(point_edges(random_points(3, 3)), max_dim=2)
        )

    def test_points_include_vertices_without_edges(self):
        text = generate("points", seed=1, points=2)
        filtration = parse_filtration(text)
        self.assertEqual(filtration.vertices, (0, 1))

    def test_star_text_format(self):
        self.assertEqual(
            generate("grid", rows=2, cols=2),
            "star\nvalue 0 0\nvalue 1 5/2\nvalue 2 3/2\nvalue 3 1/2\n0 1 3\n0 2 3\n",
        )

    def test_flag_text_sorts_edges(self):
        text = flag_text([(2, 1, Fraction(3)), (0, 2, Fraction(1, 2))])
        self.assertEqual(text, "flag\nedge 0 2 1/2\nedge 1 2 3\n")

    def test_explicit_text_with_values(self):
        text = explicit_text([(0,), (0, 1)], [Fraction(0), Fraction(3, 2)])
        self.assertEqual(text, "0 @ 0\n0 1 @ 3/2\n")

    def test_unknown_kind(self):
        with self.assertRaises(InputError) as ctx:
            generate("mystery")
        self.assertEqual(
            str(ctx.exception),
            "unknown kind 'mystery'; expected one of simplex, sphere, circle, torus, rp2, grid, points",
        )

    def test_default_generation(self):
        self.assertEqual(generate("simplex"), explicit_text(simplex_complex(4)))


if __name__ == "__main__":
    unittest.main()
