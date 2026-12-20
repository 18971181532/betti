import json
import unittest
from fractions import Fraction

from betti.filtration import explicit, flag
from betti.reduce import Bar, bar_text, reduce_filtration
from betti import report
from betti.report import (
    bars_lines,
    cert_persistence,
    check_lines,
    check_target,
    homology_lines,
    json_text,
    plural,
    sublevel_lines,
)
from betti.synth import torus_facets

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


class CertificateTests(unittest.TestCase):
    def test_certificate_shape(self):
        cert = cert_persistence(reduce_filtration(TRIANGLE))
        self.assertEqual(list(cert), ["claim", "prime", "simplices", "values", "reduce", "barcodes"])
        self.assertEqual(cert["claim"], "persistence")
        self.assertEqual(cert["prime"], 2)
        self.assertEqual(
            cert["simplices"],
            [[0], [1], [2], [0, 1], [0, 2], [1, 2], [0, 1, 2]],
        )
        self.assertEqual(cert["values"], ["0", "0", "0", "1", "1", "1", "2"])
        self.assertEqual(cert["reduce"][0], {"r": [], "v": [[0, 1]]})
        self.assertEqual(cert["reduce"][3], {"r": [[0, 1], [1, 1]], "v": [[3, 1]]})
        self.assertEqual(cert["reduce"][5], {"r": [], "v": [[3, 1], [4, 1], [5, 1]]})
        self.assertEqual(
            cert["barcodes"],
            [
                {"dim": 0, "bars": [["0", "1"], ["0", "1"], ["0", None]]},
                {"dim": 1, "bars": [["1", "2"]]},
            ],
        )

    def test_certificate_skips_empty_dimensions(self):
        cert = cert_persistence(reduce_filtration(TRIANGLE))
        self.assertEqual([group["dim"] for group in cert["barcodes"]], [0, 1])
        torus = explicit([(facet, None) for facet in torus_facets()])
        cert = cert_persistence(reduce_filtration(torus))
        self.assertEqual([group["dim"] for group in cert["barcodes"]], [0, 1, 2])
        self.assertEqual(
            cert["barcodes"],
            [
                {"dim": 0, "bars": [["0", None]]},
                {"dim": 1, "bars": [["0", None], ["0", None]]},
                {"dim": 2, "bars": [["0", None]]},
            ],
        )

    def test_certificate_fraction_values(self):
        filtration = flag([(0, 1, Fraction(3, 2))], max_dim=1)
        cert = cert_persistence(reduce_filtration(filtration, 3))
        self.assertEqual(cert["prime"], 3)
        self.assertEqual(cert["values"], ["0", "0", "3/2"])
        self.assertEqual(cert["reduce"][2], {"r": [[0, 2], [1, 1]], "v": [[2, 1]]})
        self.assertEqual(cert["barcodes"], [{"dim": 0, "bars": [["0", "3/2"], ["0", None]]}])

    def test_certificate_sorted_entries(self):
        cert = cert_persistence(reduce_filtration(TRIANGLE))
        for column in cert["reduce"]:
            for key in ("r", "v"):
                indices = [index for index, _ in column[key]]
                self.assertEqual(indices, sorted(indices))

    def test_json_round_trip(self):
        for filtration in (
            TRIANGLE,
            explicit([(facet, None) for facet in torus_facets()]),
            flag([(0, 1, 1), (1, 2, 2), (0, 2, 5)], max_dim=2),
        ):
            cert = cert_persistence(reduce_filtration(filtration))
            text = json_text(cert)
            self.assertEqual(json.loads(text), cert)

    def test_json_text_exact_format(self):
        obj = {"a": 1, "b": [1, 2, 3], "c": {"d": []}, "e": {}, "f": [[1, 2], [3, None]]}
        self.assertEqual(
            json_text(obj),
            '{\n  "a": 1,\n  "b": [1, 2, 3],\n  "c": {\n    "d": []\n  },\n  "e": {},\n'
            '  "f": [[1, 2], [3, null]]\n}',
        )

    def test_json_text_long_flat_list_breaks(self):
        obj = {"g": list(range(30))}
        text = json_text(obj)
        self.assertIn('"g": [\n    0,\n    1,', text)
        self.assertTrue(text.endswith("  ]\n}"))
        self.assertEqual(json.loads(text), obj)

    def test_json_text_scalars_and_empty(self):
        self.assertEqual(json_text(True), "true")
        self.assertEqual(json_text(None), "null")
        self.assertEqual(json_text([]), "[]")
        self.assertEqual(json_text({}), "{}")
        self.assertEqual(json_text("x"), '"x"')


class BarsLinesTests(unittest.TestCase):
    def test_triangle(self):
        lines = bars_lines(reduce_filtration(TRIANGLE))
        self.assertEqual(
            lines,
            [
                "persistent homology over F_2: 7 simplices, dimensions 0..2, values 0 .. 2",
                "dimension 0: 3 bars",
                "  [0, 1)    ############",
                "  [0, 1)    ############",
                "  [0, inf)  ########################",
                "dimension 1: 1 bar",
                "  [1, 2)                ############",
            ],
        )

    def test_single_bar_wording(self):
        lines = bars_lines(reduce_filtration(TRIANGLE))
        self.assertIn("dimension 1: 1 bar", lines)

    def test_all_infinite_bars_are_full_width(self):
        torus = explicit([(facet, None) for facet in torus_facets()])
        lines = bars_lines(reduce_filtration(torus))
        self.assertEqual(lines[0], "persistent homology over F_2: 42 simplices, dimensions 0..2, values 0 .. 0")
        for line in lines[1:]:
            if line.startswith("  "):
                self.assertTrue(line.endswith(" " + "#" * 24), line)

    def test_primed_header(self):
        lines = bars_lines(reduce_filtration(TRIANGLE, 5))
        self.assertTrue(lines[0].startswith("persistent homology over F_5:"))

    def test_art_clips_birth_at_top(self):
        reduction = reduce_filtration(
            explicit([((0,), Fraction(0)), ((1,), Fraction(1))])
        )
        lines = bars_lines(reduction)
        self.assertEqual(
            lines,
            [
                "persistent homology over F_2: 2 simplices, dimensions 0..0, values 0 .. 1",
                "dimension 0: 2 bars",
                "  [0, inf)  ########################",
                "  [1, inf)  " + " " * 23 + "#",
            ],
        )

    def test_zero_span_still_draws(self):
        bars = [Bar(0, Fraction(2), None)]
        self.assertEqual(report._art(bars[0], Fraction(2), Fraction(2)), "#" * 24)

    def test_art_minimum_length(self):
        bar = Bar(0, Fraction(0), Fraction(1, 100))
        art = report._art(bar, Fraction(0), Fraction(100))
        self.assertEqual(art, "#")


class HomologyAndSublevelTests(unittest.TestCase):
    def test_homology_lines(self):
        reduction = reduce_filtration(TRIANGLE, 3)
        self.assertEqual(
            homology_lines(reduction),
            [
                "homology over F_3: 7 simplices on 3 vertices",
                "  H_0 = 1",
                "  H_1 = 0",
                "  H_2 = 0",
            ],
        )

    def test_homology_lines_singular_vertex(self):
        reduction = reduce_filtration(explicit([((0,), None)]))
        self.assertEqual(
            homology_lines(reduction),
            ["homology over F_2: 1 simplex on 1 vertex", "  H_0 = 1"],
        )

    def test_sublevel_lines(self):
        reduction = reduce_filtration(TRIANGLE)
        self.assertEqual(
            sublevel_lines(reduction, Fraction(1, 2)),
            ["sublevel set at t = 1/2 over F_2", "  H_0 = 3", "  H_1 = 0", "  H_2 = 0"],
        )
        self.assertEqual(
            sublevel_lines(reduction, Fraction(3, 2)),
            ["sublevel set at t = 3/2 over F_2", "  H_0 = 1", "  H_1 = 1", "  H_2 = 0"],
        )

    def test_sublevel_accepts_integers(self):
        reduction = reduce_filtration(TRIANGLE)
        self.assertEqual(sublevel_lines(reduction, 1)[0], "sublevel set at t = 1 over F_2")


class CheckOutputTests(unittest.TestCase):
    def test_check_target(self):
        cert = cert_persistence(reduce_filtration(TRIANGLE))
        self.assertEqual(check_target(cert), "persistent homology over F_2 of 7 simplices")
        single = cert_persistence(reduce_filtration(explicit([((0,), None)])))
        self.assertEqual(check_target(single), "persistent homology over F_2 of 1 simplex")

    def test_check_target_fallbacks(self):
        for bad in ({}, {"prime": 2}, {"prime": "2", "simplices": []}, {"prime": True, "simplices": []}, {"prime": 2, "simplices": 3}, None, []):
            self.assertEqual(check_target(bad), "persistence certificate", bad)

    def test_check_lines_ok(self):
        cert = cert_persistence(reduce_filtration(TRIANGLE))
        self.assertEqual(
            check_lines(cert, []),
            [
                "certificate: persistent homology over F_2 of 7 simplices",
                "  V is unit upper triangular, dV = R, the pivots are distinct and below the "
                "diagonal, and the barcodes follow from the pivots",
                "  ok",
            ],
        )

    def test_check_lines_problems(self):
        cert = cert_persistence(reduce_filtration(TRIANGLE))
        self.assertEqual(
            check_lines(cert, ["first", "second"]),
            [
                "certificate: persistent homology over F_2 of 7 simplices",
                "  problem: first",
                "  problem: second",
                "  2 problems",
            ],
        )
        self.assertEqual(
            check_lines(cert, ["only"])[-1],
            "  1 problem",
        )

    def test_plural(self):
        self.assertEqual(plural(1, "bar"), "1 bar")
        self.assertEqual(plural(0, "bar"), "0 bars")
        self.assertEqual(plural(2, "bar"), "2 bars")
        self.assertEqual(plural(1, "simplex", "simplices"), "1 simplex")
        self.assertEqual(plural(3, "simplex", "simplices"), "3 simplices")

    def test_bar_text_reexported(self):
        self.assertEqual(bar_text(Bar(0, Fraction(0), None)), "[0, inf)")


if __name__ == "__main__":
    unittest.main()
