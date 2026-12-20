import unittest
from fractions import Fraction

from betti.errors import InputError
from betti.simplex import (
    boundary,
    format_rational,
    parse_rational,
    simplex_dimension,
    simplex_text,
)


class RationalTests(unittest.TestCase):
    def test_integers(self):
        self.assertEqual(parse_rational("0"), Fraction(0))
        self.assertEqual(parse_rational("42"), Fraction(42))
        self.assertEqual(parse_rational("+7"), Fraction(7))
        self.assertEqual(parse_rational("-13"), Fraction(-13))
        self.assertEqual(parse_rational("0042"), Fraction(42))

    def test_fractions(self):
        self.assertEqual(parse_rational("1/2"), Fraction(1, 2))
        self.assertEqual(parse_rational("-3/4"), Fraction(-3, 4))
        self.assertEqual(parse_rational("+6/4"), Fraction(3, 2))
        self.assertEqual(parse_rational("10/5"), Fraction(2))

    def test_decimals_are_exact(self):
        self.assertEqual(parse_rational("0.25"), Fraction(1, 4))
        self.assertEqual(parse_rational("-1.5"), Fraction(-3, 2))
        self.assertEqual(parse_rational("+0.125"), Fraction(1, 8))
        self.assertEqual(parse_rational("3.0"), Fraction(3))
        self.assertEqual(parse_rational("0.1"), Fraction(1, 10))

    def test_rejects(self):
        for text in (
            "",
            "1/2/3",
            "1.",
            ".5",
            "1e3",
            "1,5",
            "abc",
            "1 2",
            "1/",
            "--1",
            "-",
            "3.1.4",
            "½",
            "²",
        ):
            with self.assertRaises(InputError) as ctx:
                parse_rational(text)
            self.assertIn("expected a rational number", str(ctx.exception))

    def test_error_carries_location(self):
        with self.assertRaises(InputError) as ctx:
            parse_rational("oops", "f.txt:3")
        self.assertEqual(str(ctx.exception), "f.txt:3: expected a rational number, got 'oops'")

    def test_zero_denominator_message(self):
        with self.assertRaises(InputError) as ctx:
            parse_rational("5/0", "g:1")
        self.assertEqual(str(ctx.exception), "g:1: zero denominator in '5/0'")

    def test_format_rational(self):
        self.assertEqual(format_rational(Fraction(3)), "3")
        self.assertEqual(format_rational(Fraction(-4)), "-4")
        self.assertEqual(format_rational(Fraction(3, 2)), "3/2")
        self.assertEqual(format_rational(Fraction(-1, 4)), "-1/4")
        self.assertEqual(format_rational(Fraction(10, 5)), "2")

    def test_round_trip(self):
        for value in (Fraction(0), Fraction(7), Fraction(-7), Fraction(5, 3), Fraction(-11, 8)):
            self.assertEqual(parse_rational(format_rational(value)), value)


class SimplexTests(unittest.TestCase):
    def test_boundary_of_vertex_is_empty(self):
        self.assertEqual(boundary((5,)), ())

    def test_boundary_signs_alternate(self):
        self.assertEqual(
            boundary((0, 1)),
            (((1,), 1), ((0,), -1)),
        )
        self.assertEqual(
            boundary((0, 1, 2)),
            (((1, 2), 1), ((0, 2), -1), ((0, 1), 1)),
        )
        self.assertEqual(
            boundary((1, 2, 3, 4)),
            (((2, 3, 4), 1), ((1, 3, 4), -1), ((1, 2, 4), 1), ((1, 2, 3), -1)),
        )

    def test_boundary_of_boundary_is_zero(self):
        for simplex in ((0, 1), (0, 1, 2), (0, 1, 2, 3), (2, 4, 6, 8, 9)):
            total = {}
            for face, sign in boundary(simplex):
                for sub, sub_sign in boundary(face):
                    total[sub] = total.get(sub, 0) + sign * sub_sign
            self.assertEqual({k: v for k, v in total.items() if v}, {}, simplex)

    def test_boundary_faces_are_sorted(self):
        for face, _ in boundary((2, 3, 5, 7)):
            self.assertEqual(list(face), sorted(face))

    def test_simplex_text(self):
        self.assertEqual(simplex_text((0,)), "{0}")
        self.assertEqual(simplex_text((1, 2, 10)), "{1,2,10}")

    def test_simplex_dimension(self):
        self.assertEqual(simplex_dimension((3,)), 0)
        self.assertEqual(simplex_dimension((0, 4)), 1)
        self.assertEqual(simplex_dimension((0, 1, 2, 3)), 3)


if __name__ == "__main__":
    unittest.main()
