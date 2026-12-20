import unittest
from fractions import Fraction

from betti.errors import InputError
from betti.filtration import Filtration, canonical_key, explicit, flag, lower_star


def values_of(filtration):
    ordered = filtration.ordered()
    return dict(zip(ordered.simplices, ordered.values))


class ExplicitTests(unittest.TestCase):
    def test_single_vertex_defaults_to_zero(self):
        filtration = explicit([((0,), None)])
        self.assertEqual(filtration.simplices, [(0,)])
        self.assertEqual(filtration.values, [Fraction(0)])

    def test_facets_only_get_faces_for_free(self):
        filtration = explicit([((0, 1, 2), Fraction(5))])
        self.assertEqual(len(filtration.simplices), 7)
        self.assertEqual(filtration.f_vector(), (3, 3, 1))
        self.assertEqual(set(filtration.values), {Fraction(5)})

    def test_missing_face_takes_smallest_listed_coface(self):
        filtration = explicit([((0, 1, 2), Fraction(5)), ((0, 1), Fraction(2))])
        table = values_of(filtration)
        self.assertEqual(table[(0, 1)], Fraction(2))
        self.assertEqual(table[(0, 2)], Fraction(5))
        self.assertEqual(table[(1, 2)], Fraction(5))
        self.assertEqual(table[(0,)], Fraction(2))
        self.assertEqual(table[(1,)], Fraction(2))
        self.assertEqual(table[(2,)], Fraction(5))
        self.assertEqual(table[(0, 1, 2)], Fraction(5))

    def test_listed_face_below_coface_is_fine(self):
        filtration = explicit([((0, 1, 2), Fraction(3)), ((0, 1), Fraction(1)), ((0,), Fraction(-2))])
        table = values_of(filtration)
        self.assertEqual(table[(0,)], Fraction(-2))
        self.assertEqual(table[(0, 1)], Fraction(1))
        self.assertEqual(table[(0, 2)], Fraction(3))

    def test_explicit_vertices_without_edges(self):
        filtration = explicit([((0,), Fraction(1)), ((2,), Fraction(3))])
        self.assertEqual(len(filtration.simplices), 2)
        self.assertEqual(filtration.values, [Fraction(1), Fraction(3)])

    def test_listed_face_above_coface_is_rejected(self):
        with self.assertRaises(InputError) as ctx:
            explicit([((0, 1), Fraction(3)), ((0, 1, 2), Fraction(2))])
        self.assertEqual(
            str(ctx.exception),
            "simplex {0,1} has value 3 above its coface {0,1,2} with value 2",
        )

    def test_deep_face_above_coface_is_rejected(self):
        with self.assertRaises(InputError) as ctx:
            explicit([((0,), Fraction(4)), ((0, 1, 2), Fraction(3))], where="f.txt")
        self.assertEqual(
            str(ctx.exception),
            "f.txt: simplex {0} has value 4 above its coface {0,1,2} with value 3",
        )

    def test_duplicate_simplex(self):
        with self.assertRaises(InputError) as ctx:
            explicit([((0, 1), None), ((1, 0), Fraction(2))])
        self.assertIn("simplex {0,1} is listed twice", str(ctx.exception))

    def test_unsorted_vertices_are_normalised(self):
        filtration = explicit([((2, 0, 1), None)])
        self.assertEqual(len(filtration.simplices), 7)
        self.assertIn((0, 1, 2), filtration.simplices)

    def test_repeated_vertex(self):
        with self.assertRaises(InputError) as ctx:
            explicit([((0, 1, 1), None)])
        self.assertIn("vertex 1 appears twice in one simplex", str(ctx.exception))

    def test_bad_vertices(self):
        for vertices, needle in (
            ((-1,), "vertex -1 is not a nonnegative integer"),
            (("a",), "vertex 'a' is not a nonnegative integer"),
            ((1.5,), "vertex 1.5 is not a nonnegative integer"),
            ((True,), "vertex True is not a nonnegative integer"),
        ):
            with self.assertRaises(InputError) as ctx:
                explicit([(vertices, None)])
            self.assertIn(needle, str(ctx.exception))

    def test_empty_complex(self):
        with self.assertRaises(InputError) as ctx:
            explicit([])
        self.assertEqual(str(ctx.exception), "a complex must contain at least one simplex")

    def test_empty_simplex(self):
        with self.assertRaises(InputError) as ctx:
            explicit([((), None)])
        self.assertIn("a simplex needs at least one vertex", str(ctx.exception))


class LowerStarTests(unittest.TestCase):
    def test_values_are_vertex_maxima(self):
        filtration = lower_star([(0, 1, 2)], {0: Fraction(0), 1: Fraction(1), 2: Fraction(2)})
        table = values_of(filtration)
        self.assertEqual(
            table,
            {
                (0,): Fraction(0),
                (1,): Fraction(1),
                (2,): Fraction(2),
                (0, 1): Fraction(1),
                (0, 2): Fraction(2),
                (1, 2): Fraction(2),
                (0, 1, 2): Fraction(2),
            },
        )

    def test_faces_are_completed(self):
        filtration = lower_star([(0, 1), (1, 2)], {0: 0, 1: 0, 2: 0})
        self.assertEqual(len(filtration.simplices), 5)
        self.assertEqual(filtration.f_vector(), (3, 2))

    def test_shared_face_listed_twice(self):
        with self.assertRaises(InputError) as ctx:
            lower_star([(0, 1), (1, 0)], {0: 0, 1: 0})
        self.assertIn("simplex {0,1} is listed twice", str(ctx.exception))

    def test_missing_vertex_value(self):
        with self.assertRaises(InputError) as ctx:
            lower_star([(0, 1)], {0: Fraction(0)})
        self.assertEqual(
            str(ctx.exception),
            "vertex 1 has no value (add a 'value 1 <t>' line)",
        )

    def test_missing_vertex_value_with_location(self):
        with self.assertRaises(InputError) as ctx:
            lower_star([(0, 5)], {0: 0}, where="x.txt")
        self.assertEqual(
            str(ctx.exception),
            "x.txt: vertex 5 has no value (add a 'value 5 <t>' line)",
        )

    def test_empty_complex(self):
        with self.assertRaises(InputError):
            lower_star([], {})

    def test_integer_values_are_converted(self):
        filtration = lower_star([(0,)], {0: 3})
        self.assertEqual(filtration.values, [Fraction(3)])


def complete_edges(n):
    return [(i, j, 1) for i in range(n) for j in range(i + 1, n)]


class FlagTests(unittest.TestCase):
    def test_triangle_with_weights(self):
        filtration = flag([(0, 1, 1), (1, 2, 2), (0, 2, 3)], max_dim=2)
        table = values_of(filtration)
        self.assertEqual(len(table), 7)
        self.assertEqual(table[(0,)], Fraction(0))
        self.assertEqual(table[(0, 1)], Fraction(1))
        self.assertEqual(table[(1, 2)], Fraction(2))
        self.assertEqual(table[(0, 2)], Fraction(3))
        self.assertEqual(table[(0, 1, 2)], Fraction(3))

    def test_vertex_weight_raises_incident_simplices(self):
        filtration = flag([(0, 1, 1)], vertex_weights={0: Fraction(5), 2: Fraction(7)}, max_dim=2)
        table = values_of(filtration)
        self.assertEqual(table[(0,)], Fraction(5))
        self.assertEqual(table[(1,)], Fraction(0))
        self.assertEqual(table[(2,)], Fraction(7))
        self.assertEqual(table[(0, 1)], Fraction(5))
        self.assertEqual(len(table), 4)

    def test_isolated_vertices_only(self):
        filtration = flag([], vertex_weights={3: 2, 1: 0})
        self.assertEqual(filtration.f_vector(), (2,))
        self.assertEqual(values_of(filtration), {(1,): Fraction(0), (3,): Fraction(2)})

    def test_max_dim_one_keeps_only_vertices_and_edges(self):
        filtration = flag(complete_edges(4), max_dim=1)
        self.assertEqual(filtration.f_vector(), (4, 6))

    def test_max_dim_two_adds_triangles(self):
        filtration = flag(complete_edges(4), max_dim=2)
        self.assertEqual(filtration.f_vector(), (4, 6, 4))

    def test_max_dim_three_adds_tetrahedron(self):
        filtration = flag(complete_edges(4), max_dim=3)
        self.assertEqual(filtration.f_vector(), (4, 6, 4, 1))
        self.assertEqual(values_of(filtration)[(0, 1, 2, 3)], Fraction(1))

    def test_vertices_default_to_weight_zero(self):
        filtration = flag([(0, 1, 2)])
        table = values_of(filtration)
        self.assertEqual(table[(0,)], Fraction(0))
        self.assertEqual(table[(1,)], Fraction(0))
        self.assertEqual(table[(0, 1)], Fraction(2))

    def test_negative_edge_weight_is_rejected(self):
        with self.assertRaises(InputError) as ctx:
            flag([(0, 1, -2)], where="h")
        self.assertEqual(
            str(ctx.exception),
            "h: edge (0, 1) has weight -2; weights must be nonnegative",
        )

    def test_negative_vertex_weight_is_rejected(self):
        with self.assertRaises(InputError) as ctx:
            flag([], vertex_weights={0: Fraction(-3, 2)})
        self.assertEqual(
            str(ctx.exception),
            "vertex 0 has weight -3/2; weights must be nonnegative",
        )

    def test_zero_weights_are_allowed(self):
        filtration = flag([(0, 1, 0)], vertex_weights={2: 0})
        self.assertEqual(values_of(filtration)[(0, 1)], Fraction(0))
        self.assertEqual(values_of(filtration)[(2,)], Fraction(0))

    def test_unsorted_edge(self):
        filtration = flag([(2, 0, 1)], max_dim=1)
        self.assertIn((0, 2), filtration.simplices)

    def test_max_dim_bounds(self):
        for bad in (0, -1, True, "2", 1.5):
            with self.assertRaises(InputError) as ctx:
                flag([(0, 1, 1)], max_dim=bad)
            self.assertIn("max_dim must be at least 1", str(ctx.exception))

    def test_self_loop(self):
        with self.assertRaises(InputError) as ctx:
            flag([(2, 2, 1)])
        self.assertEqual(str(ctx.exception), "an edge needs two different vertices, got 2 twice")

    def test_duplicate_edge_either_order(self):
        with self.assertRaises(InputError) as ctx:
            flag([(0, 1, 1), (1, 0, 2)])
        self.assertEqual(str(ctx.exception), "edge (0, 1) is listed twice")

    def test_bad_edge_vertices(self):
        with self.assertRaises(InputError) as ctx:
            flag([(-1, 0, 1)], where="h")
        self.assertEqual(str(ctx.exception), "h: edge u must be a nonnegative integer, got -1")
        with self.assertRaises(InputError) as ctx:
            flag([(0, "a", 1)])
        self.assertIn("edge v must be a nonnegative integer", str(ctx.exception))

    def test_bad_vertex_weight_vertex(self):
        with self.assertRaises(InputError) as ctx:
            flag([], vertex_weights={-2: 1})
        self.assertIn("vertex -2 is not a nonnegative integer", str(ctx.exception))

    def test_empty_flag_complex(self):
        with self.assertRaises(InputError) as ctx:
            flag([])
        self.assertEqual(str(ctx.exception), "a flag complex needs at least one vertex")

    def test_simplex_limit(self):
        with self.assertRaises(InputError) as ctx:
            flag(complete_edges(13), max_dim=12)
        self.assertIn("more than 5000 simplices", str(ctx.exception))

    def test_complete_graph_within_limit(self):
        filtration = flag(complete_edges(6), max_dim=5)
        self.assertEqual(len(filtration.simplices), 63)


class FiltrationTests(unittest.TestCase):
    def test_length_mismatch(self):
        with self.assertRaises(InputError) as ctx:
            Filtration([(0,), (1,)], [Fraction(0)])
        self.assertEqual(str(ctx.exception), "simplices and values have different lengths")

    def test_empty(self):
        with self.assertRaises(InputError) as ctx:
            Filtration([], [])
        self.assertEqual(str(ctx.exception), "a complex must contain at least one simplex")

    def test_unsorted_simplex(self):
        with self.assertRaises(InputError) as ctx:
            Filtration([(1, 0)], [Fraction(0)])
        self.assertIn("simplex {1,0} is not a sorted tuple of distinct vertices", str(ctx.exception))

    def test_duplicate_vertex_tuple(self):
        with self.assertRaises(InputError) as ctx:
            Filtration([(0, 0)], [Fraction(0)])
        self.assertIn("not a sorted tuple of distinct vertices", str(ctx.exception))

    def test_duplicate_simplex(self):
        with self.assertRaises(InputError) as ctx:
            Filtration([(0,), (0,)], [Fraction(0), Fraction(0)])
        self.assertEqual(str(ctx.exception), "simplex {0} is listed twice")

    def test_missing_face(self):
        with self.assertRaises(InputError) as ctx:
            Filtration([(0, 1)], [Fraction(0)])
        self.assertEqual(str(ctx.exception), "simplex {0,1} is missing its face {1}")

    def test_face_above_coface(self):
        with self.assertRaises(InputError) as ctx:
            Filtration([(0,), (1,), (0, 1)], [Fraction(2), Fraction(0), Fraction(1)])
        self.assertEqual(
            str(ctx.exception),
            "face {0} of {0,1} has value 2 above the simplex value 1",
        )

    def test_where_is_attached(self):
        with self.assertRaises(InputError) as ctx:
            Filtration([(0, 1)], [Fraction(0)], where="file.txt")
        self.assertEqual(str(ctx.exception), "file.txt: simplex {0,1} is missing its face {1}")

    def test_canonical_key_orders_by_value_then_size_then_vertices(self):
        items = [((0, 1), Fraction(0)), ((1,), Fraction(0)), ((0,), Fraction(0)), ((0,), Fraction(-1))]
        ordered = sorted(items, key=lambda item: canonical_key(item[0], item[1]))
        self.assertEqual(
            ordered,
            [((0,), Fraction(-1)), ((0,), Fraction(0)), ((1,), Fraction(0)), ((0, 1), Fraction(0))],
        )

    def test_ordered_is_canonical(self):
        filtration = Filtration([(0, 1), (1,), (0,)], [Fraction(0), Fraction(0), Fraction(0)])
        ordered = filtration.ordered()
        self.assertEqual(ordered.simplices, [(0,), (1,), (0, 1)])
        self.assertEqual(ordered.ordered().simplices, ordered.simplices)
        self.assertEqual(ordered.ordered().values, ordered.values)

    def test_equality_is_order_independent(self):
        first = explicit([((0, 1), Fraction(1)), ((2,), Fraction(0))])
        second = explicit([((2,), Fraction(0)), ((1, 0), Fraction(1))])
        self.assertEqual(first, second)
        self.assertNotEqual(first, explicit([((0, 1), Fraction(2)), ((2,), Fraction(0))]))
        self.assertNotEqual(first, "not a filtration")

    def test_properties(self):
        filtration = explicit([((0, 1, 2), None), ((3,), Fraction(4))])
        self.assertEqual(filtration.size, 8)
        self.assertEqual(filtration.dimension, 2)
        self.assertEqual(filtration.vertices, (0, 1, 2, 3))
        self.assertEqual(filtration.f_vector(), (4, 3, 1))
        self.assertEqual(repr(filtration), "Filtration(8 simplices)")


if __name__ == "__main__":
    unittest.main()
