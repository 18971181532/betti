import copy
import unittest
from fractions import Fraction

from betti.errors import InputError
from betti.filtration import explicit, flag
from betti.oracle import supported_claims, verify
from betti.reduce import reduce_filtration
from betti.report import cert_persistence
from betti.synth import point_edges, random_points, rp2_facets, torus_facets
from tests.support import assert_cert_ok, triangle_certificate


def mutated(cert, change):
    copy_ = copy.deepcopy(cert)
    change(copy_)
    return copy_


class OracleBasicsTests(unittest.TestCase):
    def test_supported_claims(self):
        self.assertEqual(supported_claims(), ["persistence"])

    def test_valid_certificates_verify(self):
        cert = triangle_certificate()
        self.assertEqual(verify(cert), [])
        assert_cert_ok(self, cert)

    def test_larger_certificates_verify(self):
        for prime in (2, 3):
            filtration = explicit([(facet, None) for facet in torus_facets()])
            cert = cert_persistence(reduce_filtration(filtration, prime))
            self.assertEqual(verify(cert), [])

    def test_flag_certificate_verifies(self):
        filtration = flag(point_edges(random_points(3, 5)), max_dim=2)
        cert = cert_persistence(reduce_filtration(filtration))
        self.assertEqual(verify(cert), [])

    def test_certificate_over_three_uses_negative_coefficients_as_two(self):
        filtration = explicit(
            [((0,), Fraction(0)), ((1,), Fraction(0)), ((0, 1), Fraction(0))]
        )
        cert = cert_persistence(reduce_filtration(filtration, 3))
        self.assertEqual(cert["reduce"][2]["r"], [[0, 2], [1, 1]])
        self.assertEqual(verify(cert), [])

    def test_malformed_certificate_raises(self):
        for bad in (None, [], "x", 3):
            with self.assertRaises(InputError) as ctx:
                verify(bad)
            self.assertEqual(str(ctx.exception), "a certificate must be a JSON object")

    def test_claim_checks(self):
        with self.assertRaises(InputError) as ctx:
            verify({"claim": 1})
        self.assertEqual(str(ctx.exception), "a certificate must have a string 'claim'")
        with self.assertRaises(InputError) as ctx:
            verify({"claim": "homology"})
        self.assertEqual(
            str(ctx.exception),
            "unknown certificate claim 'homology'; expected 'persistence'",
        )


class ShapeTests(unittest.TestCase):
    def test_missing_fields(self):
        cert = triangle_certificate()
        for key in ("prime", "simplices", "values", "reduce", "barcodes"):
            broken = copy.deepcopy(cert)
            del broken[key]
            with self.assertRaises(InputError) as ctx:
                verify(broken)
            self.assertEqual(str(ctx.exception), f"certificate has no {key!r} field")

    def test_prime_type(self):
        cert = triangle_certificate()
        for bad in ("2", True, 2.0, None, [2]):
            with self.assertRaises(InputError) as ctx:
                verify(mutated(cert, lambda c: c.__setitem__("prime", bad)))
            self.assertEqual(str(ctx.exception), "'prime' must be an integer")

    def test_prime_value(self):
        cert = triangle_certificate()
        for bad in (4, 1, 0, -3, 561):
            with self.assertRaises(InputError) as ctx:
                verify(mutated(cert, lambda c: c.__setitem__("prime", bad)))
            self.assertEqual(
                str(ctx.exception), f"'prime' must be a prime number, got {bad}"
            )

    def test_simplices_shape(self):
        cert = triangle_certificate()
        cases = [
            ("x", "'simplices' must be a list"),
            ([[0, "a"]], "simplices[0] is not a list of vertex numbers"),
            ([[0.5]], "simplices[0] is not a list of vertex numbers"),
            ([[True]], "simplices[0] is not a list of vertex numbers"),
            (["0"], "simplices[0] is not a list of vertex numbers"),
            ([[]], "simplices[0] is empty"),
            ([[-1]], "simplices[0] has a negative vertex number"),
            ([[1, 0]], "simplices[0] vertices must be strictly increasing"),
            ([[0, 0]], "simplices[0] vertices must be strictly increasing"),
        ]
        for bad, message in cases:
            with self.assertRaises(InputError) as ctx:
                verify(mutated(cert, lambda c: c.__setitem__("simplices", bad)))
            self.assertEqual(str(ctx.exception), message, bad)

    def test_values_shape(self):
        cert = triangle_certificate()
        cases = [
            ("x", "'values' must be a list of rational strings"),
            ([1], "values[0] is not a string"),
            (["x"], "values[0] is not a rational number: 'x'"),
            (["1/0"], "values[0] is not a rational number: '1/0'"),
            (["1.2.3"], "values[0] is not a rational number: '1.2.3'"),
        ]
        for bad, message in cases:
            with self.assertRaises(InputError) as ctx:
                verify(mutated(cert, lambda c: c.__setitem__("values", bad)))
            self.assertEqual(str(ctx.exception), message, bad)

    def test_reduce_shape(self):
        cert = triangle_certificate()
        cases = [
            ("x", "'reduce' must be a list of columns"),
            ([1], "reduce[0] is not an object"),
            ([{"v": []}], "reduce[0] has no 'r' field"),
            ([{"r": []}], "reduce[0] has no 'v' field"),
            ([{"r": {}, "v": []}], "reduce[0].r must be a list of [index, coefficient] pairs"),
            ([{"r": [], "v": 3}], "reduce[0].v must be a list of [index, coefficient] pairs"),
            ([{"r": [[1]], "v": []}], "reduce[0].r has an entry that is not an [index, coefficient] pair"),
            ([{"r": [[1, 2, 3]], "v": []}], "reduce[0].r has an entry that is not an [index, coefficient] pair"),
            ([{"r": [[1, True]], "v": []}], "reduce[0].r has an entry that is not an [index, coefficient] pair"),
            ([{"r": [["1", 2]], "v": []}], "reduce[0].r has an entry that is not an [index, coefficient] pair"),
        ]
        for bad, message in cases:
            with self.assertRaises(InputError) as ctx:
                verify(mutated(cert, lambda c: c.__setitem__("reduce", bad)))
            self.assertEqual(str(ctx.exception), message, bad)

    def test_barcodes_shape(self):
        cert = triangle_certificate()
        cases = [
            ("x", "'barcodes' must be a list"),
            ([1], "barcodes[0] is not an object"),
            ([{"bars": []}], "barcodes[0] has no 'dim' field"),
            ([{"dim": 0}], "barcodes[0] has no 'bars' field"),
            ([{"dim": -1, "bars": []}], "barcodes[0].dim is not a nonnegative integer"),
            ([{"dim": "0", "bars": []}], "barcodes[0].dim is not a nonnegative integer"),
            ([{"dim": 0, "bars": "x"}], "barcodes[0].bars is not a list"),
            ([{"dim": 0, "bars": [["0"]]}], "barcodes[0].bars[0] is not a [birth, death] pair"),
            ([{"dim": 0, "bars": [[0, None]]}], "barcodes[0].bars[0] birth 0 is not a rational number"),
            ([{"dim": 0, "bars": [["x", None]]}], "barcodes[0].bars[0] birth 'x' is not a rational number"),
            ([{"dim": 0, "bars": [["0", "x"]]}], "barcodes[0].bars[0] death 'x' is not a rational number or null"),
            ([{"dim": 0, "bars": [["0", 2]]}], "barcodes[0].bars[0] death 2 is not a rational number or null"),
        ]
        for bad, message in cases:
            with self.assertRaises(InputError) as ctx:
                verify(mutated(cert, lambda c: c.__setitem__("barcodes", bad)))
            self.assertEqual(str(ctx.exception), message, bad)

    def test_empty_complex_raises(self):
        cert = triangle_certificate()
        cert["simplices"] = []
        cert["values"] = []
        cert["reduce"] = []
        cert["barcodes"] = []
        with self.assertRaises(InputError) as ctx:
            verify(cert)
        self.assertEqual(str(ctx.exception), "certificate lists no simplices")

    def test_length_mismatches(self):
        cert = triangle_certificate()
        problems = verify(mutated(cert, lambda c: c["values"].pop()))
        self.assertEqual(problems, ["values has 6 entries but there are 7 simplices"])
        problems = verify(mutated(cert, lambda c: c["reduce"].pop()))
        self.assertEqual(problems, ["reduce has 6 columns but there are 7 simplices"])


class ComplexProblemTests(unittest.TestCase):
    def test_duplicate_simplex(self):
        cert = triangle_certificate()
        problems = verify(mutated(cert, lambda c: c["simplices"].__setitem__(1, [0])))
        self.assertEqual(problems, ["simplices 0 and 1 are both {0}"])

    def test_values_not_non_decreasing(self):
        cert = triangle_certificate()

        def change(c):
            c["values"][0] = "1"
            c["values"][3] = "0"

        problems = verify(mutated(cert, change))
        self.assertEqual(problems[0], "simplex 1 has value 0 below simplex 0 with value 1")

    def test_missing_face(self):
        cert = {
            "claim": "persistence",
            "prime": 2,
            "simplices": [[0], [0, 1]],
            "values": ["0", "0"],
            "reduce": [{"r": [], "v": [[0, 1]]}, {"r": [[0, 1], [1, 1]], "v": [[1, 1]]}],
            "barcodes": [{"dim": 0, "bars": [["0", None]]}],
        }
        self.assertEqual(
            verify(cert),
            [
                "simplex {0,1} (index 1) is missing its face {1}",
                "column 1: dV differs from R at index 1 (dV has 0, R has 1)",
                "column 1: R has an entry at index 1, not below the column index",
            ],
        )

    def test_face_after_coface(self):
        cert = {
            "claim": "persistence",
            "prime": 2,
            "simplices": [[0], [0, 1], [1]],
            "values": ["0", "0", "0"],
            "reduce": [
                {"r": [], "v": [[0, 1]]},
                {"r": [[0, 1], [2, 1]], "v": [[1, 1]]},
                {"r": [], "v": [[2, 1]]},
            ],
            "barcodes": [{"dim": 0, "bars": [["0", None]]}],
        }
        self.assertEqual(
            verify(cert),
            [
                "simplex {0,1} at index 1 comes before its face {1} at index 2",
                "column 1: R has an entry at index 2, not below the column index",
                "dimension 0: the reduction gives bar [0, inf), which the certificate omits",
            ],
        )


class WitnessTests(unittest.TestCase):
    def test_v_diagonal_missing(self):
        cert = triangle_certificate()
        problems = verify(mutated(cert, lambda c: c["reduce"][0].__setitem__("v", [])))
        self.assertEqual(problems, ["column 0: V has no coefficient 1 at index 0"])

    def test_v_diagonal_not_one(self):
        cert = triangle_certificate()
        problems = verify(mutated(cert, lambda c: c["reduce"][0].__setitem__("v", [[0, 2]])))
        self.assertEqual(
            problems,
            [
                "reduce[0].v has coefficient 2 at index 0, not reduced modulo 2",
                "column 0: V has no coefficient 1 at index 0",
            ],
        )

    def test_v_entry_above_diagonal(self):
        cert = triangle_certificate()
        problems = verify(mutated(cert, lambda c: c["reduce"][0].__setitem__("v", [[0, 1], [1, 1]])))
        self.assertEqual(problems, ["column 0: V has an entry at index 1 above the diagonal"])

    def test_v_diagonal_not_one_mod_three(self):
        base = explicit(
            [((0,), Fraction(0)), ((1,), Fraction(0)), ((0, 1), Fraction(0))]
        )
        cert = cert_persistence(reduce_filtration(base, 3))
        self.assertEqual(verify(cert), [])
        cert["reduce"][0]["v"] = [[0, 3]]
        problems = verify(cert)
        self.assertEqual(problems[0], "reduce[0].v has coefficient 3 at index 0, not reduced modulo 3")
        self.assertIn("column 0: V has no coefficient 1 at index 0", problems)

    def test_coefficient_zero_is_rejected(self):
        cert = triangle_certificate()
        problems = verify(mutated(cert, lambda c: c["reduce"][3]["r"].__setitem__(0, [0, 0])))
        self.assertEqual(problems[0], "reduce[3].r has coefficient 0 at index 0, not reduced modulo 2")

    def test_index_out_of_range(self):
        cert = triangle_certificate()
        problems = verify(mutated(cert, lambda c: c["reduce"][0].__setitem__("v", [[7, 1]])))
        self.assertEqual(
            problems,
            [
                "reduce[0].v refers to index 7 outside 0..6",
                "column 0: V has no coefficient 1 at index 0",
            ],
        )

    def test_negative_index(self):
        cert = triangle_certificate()
        problems = verify(mutated(cert, lambda c: c["reduce"][0].__setitem__("v", [[-1, 1], [0, 1]])))
        self.assertEqual(problems, ["reduce[0].v refers to index -1 outside 0..6"])

    def test_duplicate_index_in_column(self):
        cert = triangle_certificate()
        problems = verify(mutated(cert, lambda c: c["reduce"][0].__setitem__("v", [[0, 1], [0, 1]])))
        self.assertEqual(problems, ["reduce[0].v lists index 0 twice"])

    def test_dv_differs_from_r(self):
        cert = triangle_certificate()
        problems = verify(mutated(cert, lambda c: c["reduce"][3].__setitem__("r", [[0, 1]])))
        self.assertEqual(problems, ["column 3: dV differs from R at index 1 (dV has 1, R has 0)"])

    def test_r_entry_not_below_column_index(self):
        cert = triangle_certificate()

        def change(c):
            c["reduce"][3]["r"] = [[3, 1]]
            c["reduce"][3]["v"] = [[3, 1]]

        problems = verify(mutated(cert, change))
        self.assertIn("column 3: R has an entry at index 3, not below the column index", problems)

    def test_shared_pivot(self):
        cert = {
            "claim": "persistence",
            "prime": 2,
            "simplices": [[0], [1], [2], [0, 2], [1, 2]],
            "values": ["0", "0", "0", "0", "0"],
            "reduce": [
                {"r": [], "v": [[0, 1]]},
                {"r": [], "v": [[1, 1]]},
                {"r": [], "v": [[2, 1]]},
                {"r": [[0, 1], [2, 1]], "v": [[3, 1]]},
                {"r": [[1, 1], [2, 1]], "v": [[4, 1]]},
            ],
            "barcodes": [{"dim": 0, "bars": [["0", None], ["0", None]]}],
        }
        self.assertEqual(verify(cert), ["columns 3 and 4 share the pivot 2"])

    def test_tampered_reduction_matrix(self):
        cert = triangle_certificate()
        cert["reduce"][5]["r"] = [[1, 1]]
        problems = verify(cert)
        self.assertTrue(any(problem.startswith("column 5: dV differs from R") for problem in problems))


class BarcodeTests(unittest.TestCase):
    def test_zero_length_bar_claimed(self):
        cert = triangle_certificate()
        problems = verify(mutated(cert, lambda c: c["barcodes"][0]["bars"].append(["0", "0"])))
        self.assertEqual(problems, ["dimension 0: claimed bar [0, 0) has death not above birth"])

    def test_death_below_birth_claimed(self):
        cert = triangle_certificate()
        problems = verify(mutated(cert, lambda c: c["barcodes"][0]["bars"].append(["2", "1"])))
        self.assertEqual(problems, ["dimension 0: claimed bar [2, 1) has death not above birth"])

    def test_missing_bar(self):
        cert = triangle_certificate()
        problems = verify(mutated(cert, lambda c: c["barcodes"][0]["bars"].pop()))
        self.assertEqual(
            problems,
            ["dimension 0: the reduction gives bar [0, inf), which the certificate omits"],
        )

    def test_changed_bar(self):
        cert = triangle_certificate()

        def change(c):
            c["barcodes"][0]["bars"][0] = ["0", "5"]

        self.assertEqual(
            verify(mutated(cert, change)),
            [
                "dimension 0: the reduction gives bar [0, 1), which the certificate omits",
                "dimension 0: certificate bar [0, 5) is not produced by the reduction",
            ],
        )

    def test_missing_bar_group(self):
        cert = triangle_certificate()
        problems = verify(mutated(cert, lambda c: c["barcodes"].pop(1)))
        self.assertEqual(
            problems,
            ["dimension 1: the reduction gives bar [1, 2), which the certificate omits"],
        )

    def test_extra_bar_dimension(self):
        cert = triangle_certificate()
        problems = verify(
            mutated(cert, lambda c: c["barcodes"].append({"dim": 2, "bars": [["1", None]]}))
        )
        self.assertEqual(
            problems, ["dimension 2: certificate bar [1, inf) is not produced by the reduction"]
        )

    def test_duplicate_bar(self):
        cert = triangle_certificate()
        problems = verify(
            mutated(cert, lambda c: c["barcodes"][0]["bars"].append(["0", "1"]))
        )
        self.assertEqual(
            problems, ["dimension 0: certificate bar [0, 1) is not produced by the reduction"]
        )

    def test_group_order_is_irrelevant(self):
        cert = triangle_certificate()
        cert["barcodes"].reverse()
        self.assertEqual(verify(cert), [])

    def test_bar_order_inside_group_is_irrelevant(self):
        cert = triangle_certificate()
        cert["barcodes"][0]["bars"].reverse()
        self.assertEqual(verify(cert), [])

    def test_barcodes_with_decimal_spelling(self):
        cert = {
            "claim": "persistence",
            "prime": 2,
            "simplices": [[0], [1]],
            "values": ["0", "0.5"],
            "reduce": [{"r": [], "v": [[0, 1]]}, {"r": [], "v": [[1, 1]]}],
            "barcodes": [{"dim": 0, "bars": [["0.0", None], ["1/2", None]]}],
        }
        self.assertEqual(verify(cert), [])


class AlternativeOrderTests(unittest.TestCase):
    def test_swapping_equal_value_isolated_vertices_still_verifies(self):
        cert = {
            "claim": "persistence",
            "prime": 2,
            "simplices": [[1], [0]],
            "values": ["0", "0"],
            "reduce": [{"r": [], "v": [[0, 1]]}, {"r": [], "v": [[1, 1]]}],
            "barcodes": [{"dim": 0, "bars": [["0", None], ["0", None]]}],
        }
        self.assertEqual(verify(cert), [])

    def test_hemisphere_free_reduction_is_accepted(self):
        # Triangle with values all zero: every pair has zero length, so the only
        # recorded bar is the infinite H_0 class.
        cert = cert_persistence(
            reduce_filtration(explicit([((0, 1, 2), Fraction(0))]))
        )
        self.assertEqual(verify(cert), [])
        self.assertEqual(cert["barcodes"], [{"dim": 0, "bars": [["0", None]]}])

    def test_rp2_certificates_over_two_and_three(self):
        filtration = explicit([(facet, None) for facet in rp2_facets()])
        two = cert_persistence(reduce_filtration(filtration, 2))
        three = cert_persistence(reduce_filtration(filtration, 3))
        self.assertEqual(verify(two), [])
        self.assertEqual(verify(three), [])
        self.assertEqual(two["barcodes"][-1], {"dim": 2, "bars": [["0", None]]})
        self.assertEqual(three["barcodes"], [{"dim": 0, "bars": [["0", None]]}])


if __name__ == "__main__":
    unittest.main()
