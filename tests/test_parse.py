import unittest
from fractions import Fraction

from betti.errors import InputError
from betti.filtration import explicit, flag, lower_star
from betti.parse import parse_filtration


def table(filtration):
    ordered = filtration.ordered()
    return dict(zip(ordered.simplices, ordered.values))


class ExplicitParsingTests(unittest.TestCase):
    def test_line_without_value_defaults_to_zero(self):
        filtration = parse_filtration("0 1 2\n")
        self.assertEqual(filtration.f_vector(), (3, 3, 1))
        self.assertEqual(set(filtration.values), {Fraction(0)})

    def test_values_after_at(self):
        filtration = parse_filtration("0 1 @ 3/2\n2 @ -0.5\n")
        result = table(filtration)
        self.assertEqual(result[(0, 1)], Fraction(3, 2))
        self.assertEqual(result[(2,)], Fraction(-1, 2))
        self.assertEqual(result[(0,)], Fraction(3, 2))

    def test_comments_and_blank_lines(self):
        text = "# leading comment\n\n  0 1 2   # trailing\n\t# another\n 3 @ 1 \n"
        filtration = parse_filtration(text)
        self.assertEqual(filtration.f_vector(), (4, 3, 1))
        self.assertEqual(table(filtration)[(3,)], Fraction(1))

    def test_windows_line_endings(self):
        filtration = parse_filtration("0 @ 0\r\n0 1 @ 1\r\n")
        self.assertEqual(filtration.f_vector(), (2, 1))

    def test_explicit_header(self):
        filtration = parse_filtration("complex\n0 @ 2\n")
        self.assertEqual(table(filtration), {(0,): Fraction(2)})

    def test_leading_zeros_in_vertex(self):
        filtration = parse_filtration("007 08 @ 1\n")
        self.assertEqual(sorted(filtration.vertices), [7, 8])

    def test_trailing_comment_after_value(self):
        filtration = parse_filtration("0 @ 1 # one\n")
        self.assertEqual(table(filtration), {(0,): Fraction(1)})

    def test_at_errors(self):
        cases = [
            ("0 1 @\n", "t:1: '@' must be followed by exactly one filtration value"),
            ("0 1 @ 1 2\n", "t:1: '@' must be followed by exactly one filtration value"),
            ("@ 1\n", "t:1: a simplex needs at least one vertex before '@'"),
            ("0 @ 1 @ 2\n", "t:1: '@' may appear only once on a line"),
        ]
        for text, message in cases:
            with self.assertRaises(InputError) as ctx:
                parse_filtration(text, "t")
            self.assertEqual(str(ctx.exception), message, text)

    def test_bad_vertex_tokens(self):
        for text, token in (("0 x\n", "x"), ("0 -1\n", "-1"), ("0 1.5\n", "1.5"), ("a\n", "a")):
            with self.assertRaises(InputError) as ctx:
                parse_filtration(text, "t")
            self.assertEqual(
                str(ctx.exception),
                f"t:1: expected a nonnegative integer vertex, got '{token}'",
            )

    def test_bad_value_tokens(self):
        cases = [
            ("0 @ x\n", "t:1: expected a rational number, got 'x'"),
            ("0 @ 1/0\n", "t:1: zero denominator in '1/0'"),
            ("0 @ 1/2/3\n", "t:1: expected a rational number, got '1/2/3'"),
            ("0 @ 1.2.3\n", "t:1: expected a rational number, got '1.2.3'"),
        ]
        for text, message in cases:
            with self.assertRaises(InputError) as ctx:
                parse_filtration(text, "t")
            self.assertEqual(str(ctx.exception), message, text)

    def test_duplicate_simplex_names_source(self):
        with self.assertRaises(InputError) as ctx:
            parse_filtration("0 1\n1 0 @ 2\n", "f.txt")
        self.assertEqual(str(ctx.exception), "f.txt: simplex {0,1} is listed twice")

    def test_duplicate_vertex_in_line(self):
        with self.assertRaises(InputError) as ctx:
            parse_filtration("0 1 1\n", "f.txt")
        self.assertEqual(str(ctx.exception), "f.txt: vertex 1 appears twice in one simplex")

    def test_face_above_coface_uses_source(self):
        with self.assertRaises(InputError) as ctx:
            parse_filtration("0 1 @ 3\n0 1 2 @ 2\n", "f.txt")
        self.assertEqual(
            str(ctx.exception),
            "f.txt: simplex {0,1} has value 3 above its coface {0,1,2} with value 2",
        )

    def test_empty_inputs(self):
        for text in ("", "# only a comment\n", "\n\n", "complex\n"):
            with self.assertRaises(InputError) as ctx:
                parse_filtration(text, "f.txt")
            self.assertEqual(str(ctx.exception), "f.txt: a complex file needs at least one simplex line")

    def test_header_not_first(self):
        with self.assertRaises(InputError) as ctx:
            parse_filtration("0\nflag\n", "t")
        self.assertEqual(
            str(ctx.exception),
            "t:2: 'flag' is only allowed as the first line of a file",
        )


class StarParsingTests(unittest.TestCase):
    def test_star_file(self):
        text = "star\nvalue 0 0\nvalue 1 1/2\n0 1\n"
        filtration = parse_filtration(text)
        self.assertEqual(
            table(filtration),
            {(0,): Fraction(0), (1,): Fraction(1, 2), (0, 1): Fraction(1, 2)},
        )

    def test_star_completes_faces(self):
        text = "star\nvalue 0 0\nvalue 1 1\nvalue 2 2\n0 1 2\n"
        filtration = parse_filtration(text)
        self.assertEqual(filtration.f_vector(), (3, 3, 1))

    def test_value_line_format(self):
        for text, message in (
            ("star\nvalue 0\n", "t:2: a value line reads 'value <vertex> <rational>'"),
            ("star\nvalue 0 1 2\n", "t:2: a value line reads 'value <vertex> <rational>'"),
            ("star\nvalue z 1\n0\n", "t:2: expected a nonnegative integer vertex, got 'z'"),
            ("star\nvalue 0 1\nvalue 0 2\n0\n", "t:3: vertex 0 is given a value twice"),
        ):
            with self.assertRaises(InputError) as ctx:
                parse_filtration(text, "t")
            self.assertEqual(str(ctx.exception), message, text)

    def test_simplex_with_at_is_rejected(self):
        with self.assertRaises(InputError) as ctx:
            parse_filtration("star\n0 1 @ 2\n", "t")
        self.assertIn("simplices in a star file carry no value", str(ctx.exception))
        self.assertTrue(str(ctx.exception).startswith("t:2: "))

    def test_star_needs_a_simplex(self):
        with self.assertRaises(InputError) as ctx:
            parse_filtration("star\nvalue 0 1\n", "t")
        self.assertEqual(str(ctx.exception), "t: a star file needs at least one simplex line")

    def test_star_missing_vertex_value(self):
        with self.assertRaises(InputError) as ctx:
            parse_filtration("star\n0 1\n", "t")
        self.assertEqual(
            str(ctx.exception),
            "t: vertex 0 has no value (add a 'value 0 <t>' line)",
        )


class FlagParsingTests(unittest.TestCase):
    def test_flag_file(self):
        text = "flag\nedge 0 1 1\nedge 1 2 2\nedge 0 2 3\nvertex 3 4\n"
        filtration = parse_filtration(text)
        result = table(filtration)
        self.assertEqual(len(result), 8)
        self.assertEqual(result[(0, 1)], Fraction(1))
        self.assertEqual(result[(0, 1, 2)], Fraction(3))
        self.assertEqual(result[(3,)], Fraction(4))

    def test_dim_option_truncates_cliques(self):
        text = "flag\nedge 0 1 1\nedge 1 2 2\nedge 0 2 3\n"
        self.assertEqual(parse_filtration(text, max_dim=1).f_vector(), (3, 3))
        self.assertEqual(parse_filtration(text, max_dim=2).f_vector(), (3, 3, 1))

    def test_matches_builder(self):
        edges = [(0, 1, Fraction(1)), (1, 2, Fraction(2)), (0, 2, Fraction(3))]
        text = "flag\nedge 1 0 1\nedge 1 2 2\nedge 0 2 3\n"
        self.assertEqual(parse_filtration(text), flag(edges, max_dim=3))

    def test_edge_line_format(self):
        for text, message in (
            ("flag\nedge 0 1\n", "t:2: an edge line reads 'edge <u> <v> <rational>'"),
            ("flag\nedge 0 1 1 2\n", "t:2: an edge line reads 'edge <u> <v> <rational>'"),
            ("flag\nedge -1 0 1\n", "t:2: expected a nonnegative integer vertex, got '-1'"),
            ("flag\nedge 0 1 z\n", "t:2: expected a rational number, got 'z'"),
            ("flag\nvertex 0\n", "t:2: a vertex line reads 'vertex <v> <rational>'"),
            ("flag\nvertex 0 1\nvertex 0 2\nedge 1 2 3\n", "t:3: vertex 0 is given a weight twice"),
            ("flag\nblah 1 2\n", "t:2: unknown flag line 'blah'; expected 'edge' or 'vertex'"),
        ):
            with self.assertRaises(InputError) as ctx:
                parse_filtration(text, "t")
            self.assertEqual(str(ctx.exception), message, text)

    def test_flag_edge_errors_use_source(self):
        cases = [
            ("flag\nedge 0 0 1\n", "f: an edge needs two different vertices, got 0 twice"),
            ("flag\nedge 0 1 1\nedge 1 0 2\n", "f: edge (0, 1) is listed twice"),
            ("flag\n", "f: a flag file needs at least one vertex or edge line"),
        ]
        for text, message in cases:
            with self.assertRaises(InputError) as ctx:
                parse_filtration(text, "f")
            self.assertEqual(str(ctx.exception), message, text)

    def test_star_and_explicit_equivalence(self):
        star_form = lower_star([(0, 1, 2)], {0: Fraction(0), 1: Fraction(1), 2: Fraction(2)})
        parsed_star = parse_filtration("star\nvalue 0 0\nvalue 1 1\nvalue 2 2\n0 1 2\n")
        self.assertEqual(parsed_star, star_form)
        parsed_explicit = parse_filtration(
            "0 1 2 @ 2\n0 1 @ 1\n0 2 @ 2\n1 2 @ 2\n0 @ 0\n1 @ 1\n2 @ 2\n"
        )
        self.assertEqual(parsed_explicit, star_form)
        explicit_form = explicit(
            [
                ((0, 1, 2), Fraction(2)),
                ((0, 1), Fraction(1)),
                ((0,), Fraction(0)),
                ((1,), Fraction(1)),
                ((2,), Fraction(2)),
            ]
        )
        self.assertEqual(explicit_form, star_form)


if __name__ == "__main__":
    unittest.main()
