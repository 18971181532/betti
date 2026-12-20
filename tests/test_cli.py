import io
import json
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout

from betti import __version__
from betti.cli import main
from betti.filtration import explicit
from betti.parse import parse_filtration
from betti.report import bars_lines, cert_persistence
from betti.reduce import reduce_filtration
from betti.synth import generate, torus_facets

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXAMPLES = os.path.join(ROOT, "examples")


def example(name):
    return os.path.join(EXAMPLES, name)


def run(args, stdin=None):
    out, err = io.StringIO(), io.StringIO()
    saved = sys.stdin
    if stdin is not None:
        sys.stdin = io.StringIO(stdin)
    try:
        with redirect_stdout(out), redirect_stderr(err):
            code = main(args)
    finally:
        sys.stdin = saved
    return code, out.getvalue(), err.getvalue()


class BasicsTests(unittest.TestCase):
    def test_version(self):
        code, out, err = run(["version"])
        self.assertEqual((code, out, err), (0, f"betti {__version__}\n", ""))

    def test_no_command(self):
        code, out, err = run([])
        self.assertEqual(code, 3)
        self.assertEqual(out, "")
        self.assertEqual(
            err,
            "betti: error: no command given; try 'betti --help' (commands: bars, "
            "homology, check, gen, demo, version)\n",
        )

    def test_unknown_command(self):
        code, out, err = run(["frobnicate"])
        self.assertEqual(code, 3)
        self.assertIn("invalid choice", err)
        self.assertTrue(err.startswith("betti: error: "))

    def test_top_level_help(self):
        code, out, err = run(["--help"])
        self.assertEqual(code, 0)
        self.assertIn("persistent homology", out)
        for verb in ("bars", "homology", "check", "gen", "demo", "version"):
            self.assertIn(verb, out)

    def test_subcommand_help(self):
        code, out, err = run(["bars", "--help"])
        self.assertEqual(code, 0)
        self.assertIn("usage: betti bars", out)
        self.assertIn("--prime", out)
        self.assertIn("--at", out)
        self.assertIn("--json", out)
        code, out, err = run(["check", "--help"])
        self.assertIn("usage: betti check", out)

    def test_demo(self):
        code, out, err = run(["demo"])
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        lines = out.strip().splitlines()
        self.assertEqual(len(lines), 9)
        self.assertTrue(lines[0].startswith("[1/7] torus"))
        self.assertTrue(lines[-1] == "all 7 claims hold")
        for number in range(1, 8):
            self.assertTrue(any(line.startswith(f"[{number}/7]") for line in lines), number)


class BarsCommandTests(unittest.TestCase):
    def test_triangle(self):
        code, out, err = run(["bars", example("triangle.txt")])
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        with open(example("triangle.txt"), encoding="utf-8") as handle:
            expected = reduce_filtration(parse_filtration(handle.read()))
        self.assertEqual(out, "\n".join(bars_lines(expected)) + "\n")
        self.assertIn("[1, 2)", out)

    def test_torus_plain(self):
        code, out, err = run(["bars", example("torus.txt")])
        self.assertEqual(code, 0)
        self.assertEqual(
            out.splitlines(),
            [
                "persistent homology over F_2: 42 simplices, dimensions 0..2, values 0 .. 0",
                "dimension 0: 1 bar",
                "  [0, inf)  ########################",
                "dimension 1: 2 bars",
                "  [0, inf)  ########################",
                "  [0, inf)  ########################",
                "dimension 2: 1 bar",
                "  [0, inf)  ########################",
            ],
        )

    def test_torus_prime_three(self):
        code, out, err = run(["bars", example("torus.txt"), "--prime", "3"])
        self.assertEqual(code, 0)
        self.assertTrue(out.startswith("persistent homology over F_3: 42 simplices"))
        self.assertEqual(
            sum(1 for line in out.splitlines() if line.startswith("dimension ")), 3
        )

    def test_rp2_over_two_and_three(self):
        code, out, err = run(["bars", example("rp2.txt")])
        self.assertEqual(code, 0)
        self.assertIn("dimension 1: 1 bar", out)
        self.assertIn("dimension 2: 1 bar", out)
        code, out, err = run(["bars", example("rp2.txt"), "--prime", "3"])
        self.assertEqual(code, 0)
        self.assertNotIn("dimension 1", out)
        self.assertEqual(
            sum(1 for line in out.splitlines() if line.startswith("dimension ")), 1
        )

    def test_flag_example(self):
        code, out, err = run(["bars", example("flag.txt")])
        self.assertEqual(code, 0)
        self.assertIn("  [4, 5)", out)
        self.assertIn("dimension 1: 1 bar", out)

    def test_grid_example(self):
        code, out, err = run(["bars", example("grid.txt")])
        self.assertEqual(code, 0)
        self.assertIn("dimension 1: 1 bar", out)
        self.assertIn("[5/2, 3)", out)

    def test_cloud_example(self):
        code, out, err = run(["bars", example("cloud.txt")])
        self.assertEqual(code, 0)
        self.assertEqual(
            out.splitlines()[0],
            "persistent homology over F_2: 56 simplices, dimensions 0..3, values 0 .. 17",
        )

    def test_at_threshold(self):
        code, out, err = run(["bars", example("grid.txt"), "--at", "3/2"])
        self.assertEqual(code, 0)
        self.assertEqual(
            out,
            "sublevel set at t = 3/2 over F_2\n  H_0 = 2\n  H_1 = 0\n  H_2 = 0\n",
        )

    def test_at_decimal_threshold(self):
        code, out, err = run(["bars", example("triangle.txt"), "--at", "1.5"])
        self.assertEqual(code, 0)
        self.assertEqual(
            out,
            "sublevel set at t = 3/2 over F_2\n  H_0 = 1\n  H_1 = 1\n  H_2 = 0\n",
        )

    def test_at_and_json_conflict(self):
        code, out, err = run(["bars", example("triangle.txt"), "--at", "1", "--json"])
        self.assertEqual(code, 3)
        self.assertEqual(out, "")
        self.assertEqual(err, "betti: error: --at cannot be combined with --json\n")

    def test_bad_at_value(self):
        code, out, err = run(["bars", example("triangle.txt"), "--at", "abc"])
        self.assertEqual(code, 3)
        self.assertEqual(err, "betti: error: --at: expected a rational number, got 'abc'\n")

    def test_bad_prime(self):
        code, out, err = run(["bars", example("triangle.txt"), "--prime", "4"])
        self.assertEqual(code, 3)
        self.assertEqual(
            err, "betti: error: the coefficient prime must be a prime number, got 4\n"
        )

    def test_prime_not_a_number(self):
        code, out, err = run(["bars", example("triangle.txt"), "--prime", "two"])
        self.assertEqual(code, 3)
        self.assertIn("invalid int value", err)

    def test_missing_file(self):
        path = os.path.join(EXAMPLES, "no-such-file.txt")
        code, out, err = run(["bars", path])
        self.assertEqual(code, 3)
        self.assertIn(f"betti: error: {path}: cannot read complex:", err)

    def test_missing_argument(self):
        code, out, err = run(["bars"])
        self.assertEqual(code, 3)
        self.assertIn("the following arguments are required: file", err)

    def test_bad_complex_file_reports_line(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "bad.txt")
            with open(path, "w", encoding="utf-8", newline="\n") as handle:
                handle.write("0 1 @ 1\n1 x\n")
            code, out, err = run(["bars", path])
            self.assertEqual(code, 3)
            self.assertEqual(
                err,
                f"betti: error: {path}:2: expected a nonnegative integer vertex, got 'x'\n",
            )

    def test_stdin(self):
        code, out, err = run(["bars", "-"], stdin="0 1 @ 1\n")
        self.assertEqual(code, 0)
        self.assertEqual(
            out,
            "persistent homology over F_2: 3 simplices, dimensions 0..1, values 1 .. 1\n"
            "dimension 0: 1 bar\n"
            "  [1, inf)  ########################\n",
        )

    def test_dim_cap_for_flag_input(self):
        text = "flag\nedge 0 1 1\nedge 1 2 1\nedge 0 2 1\n"
        code, out, err = run(["bars", "-", "--dim", "1"], stdin=text)
        self.assertEqual(code, 0)
        self.assertTrue(
            out.startswith("persistent homology over F_2: 6 simplices, dimensions 0..1")
        )
        self.assertIn("dimension 1: 1 bar", out)
        self.assertIn("  [1, inf)", out)
        code, out, err = run(["bars", "-", "--dim", "2"], stdin=text)
        self.assertEqual(code, 0)
        self.assertTrue(
            out.startswith("persistent homology over F_2: 7 simplices, dimensions 0..2")
        )

    def test_json_certificate(self):
        code, out, err = run(["bars", example("triangle.txt"), "--json"])
        self.assertEqual(code, 0)
        cert = json.loads(out)
        self.assertEqual(cert["claim"], "persistence")
        self.assertEqual(cert["prime"], 2)
        self.assertEqual(len(cert["simplices"]), 7)
        self.assertEqual(
            cert["barcodes"],
            [
                {"dim": 0, "bars": [["0", "1"], ["0", "1"], ["0", None]]},
                {"dim": 1, "bars": [["1", "2"]]},
            ],
        )
        self.assertEqual(out, __import__("betti.report", fromlist=["json_text"]).json_text(cert) + "\n")


class HomologyCommandTests(unittest.TestCase):
    def test_rp2(self):
        code, out, err = run(["homology", example("rp2.txt")])
        self.assertEqual(code, 0)
        self.assertEqual(
            out,
            "homology over F_2: 31 simplices on 6 vertices\n  H_0 = 1\n  H_1 = 1\n  H_2 = 1\n",
        )

    def test_rp2_over_three(self):
        code, out, err = run(["homology", example("rp2.txt"), "--prime", "3"])
        self.assertEqual(code, 0)
        self.assertEqual(
            out,
            "homology over F_3: 31 simplices on 6 vertices\n  H_0 = 1\n  H_1 = 0\n  H_2 = 0\n",
        )

    def test_torus(self):
        code, out, err = run(["homology", example("torus.txt")])
        self.assertEqual(code, 0)
        self.assertEqual(
            out,
            "homology over F_2: 42 simplices on 7 vertices\n  H_0 = 1\n  H_1 = 2\n  H_2 = 1\n",
        )

    def test_json_matches_report(self):
        code, out, err = run(["homology", example("torus.txt"), "--json"])
        self.assertEqual(code, 0)
        cert = json.loads(out)
        expected = cert_persistence(
            reduce_filtration(explicit([(facet, None) for facet in torus_facets()]))
        )
        self.assertEqual(cert, expected)

    def test_bad_prime(self):
        code, out, err = run(["homology", example("torus.txt"), "--prime", "6"])
        self.assertEqual(code, 3)
        self.assertIn("prime number, got 6", err)


class CheckCommandTests(unittest.TestCase):
    def setUp(self):
        self.cert_text = run(["bars", example("triangle.txt"), "--json"])[1]
        self.cert = json.loads(self.cert_text)

    def test_check_from_stdin(self):
        code, out, err = run(["check"], stdin=self.cert_text)
        self.assertEqual(code, 0)
        self.assertEqual(
            out,
            "certificate: persistent homology over F_2 of 7 simplices\n"
            "  V is unit upper triangular, dV = R, the pivots are distinct and below the "
            "diagonal, and the barcodes follow from the pivots\n"
            "  ok\n",
        )

    def test_check_dash(self):
        code, out, err = run(["check", "-"], stdin=self.cert_text)
        self.assertEqual(code, 0)

    def test_check_file(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "cert.json")
            with open(path, "w", encoding="utf-8", newline="\n") as handle:
                handle.write(self.cert_text)
            code, out, err = run(["check", path])
            self.assertEqual(code, 0)
            self.assertIn("  ok\n", out)

    def test_check_ok_json(self):
        code, out, err = run(["check", "--json"], stdin=self.cert_text)
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(out), {"claim": "persistence", "ok": True, "problems": []})

    def test_check_tampered_barcode(self):
        cert = json.loads(self.cert_text)
        cert["barcodes"][1]["bars"][0][1] = "7"
        code, out, err = run(["check"], stdin=json.dumps(cert))
        self.assertEqual(code, 1)
        self.assertEqual(err, "")
        self.assertEqual(
            out,
            "certificate: persistent homology over F_2 of 7 simplices\n"
            "  problem: dimension 1: the reduction gives bar [1, 2), which the certificate omits\n"
            "  problem: dimension 1: certificate bar [1, 7) is not produced by the reduction\n"
            "  2 problems\n",
        )

    def test_check_tampered_json(self):
        cert = json.loads(self.cert_text)
        cert["reduce"][0]["v"] = [[0, 2]]
        code, out, err = run(["check", "--json"], stdin=json.dumps(cert))
        self.assertEqual(code, 1)
        payload = json.loads(out)
        self.assertEqual(payload["claim"], "persistence")
        self.assertFalse(payload["ok"])
        self.assertTrue(payload["problems"])

    def test_check_single_problem_wording(self):
        cert = json.loads(self.cert_text)
        cert["barcodes"][1]["bars"] = []
        code, out, err = run(["check"], stdin=json.dumps(cert))
        self.assertEqual(code, 1)
        self.assertEqual(out.splitlines()[-1], "  1 problem")

    def test_check_malformed_certificate(self):
        code, out, err = run(["check"], stdin='{"claim": "persistence"}')
        self.assertEqual(code, 3)
        self.assertEqual(out, "")
        self.assertEqual(
            err, "betti: error: <stdin>: certificate has no 'prime' field\n"
        )

    def test_check_claim_type_error(self):
        code, out, err = run(["check", "file.json"], stdin=None)
        self.assertEqual(code, 3)
        self.assertIn("cannot read certificate", err)
        code, out, err = run(["check", "-"], stdin='{"claim": 5}')
        self.assertEqual(code, 3)
        self.assertEqual(
            err, "betti: error: <stdin>: a certificate must have a string 'claim'\n"
        )

    def test_check_not_json(self):
        code, out, err = run(["check"], stdin="not json")
        self.assertEqual(code, 3)
        self.assertEqual(
            err, "betti: error: <stdin>: not valid JSON: Expecting value (line 1)\n"
        )

    def test_check_complex_file_is_not_json(self):
        code, out, err = run(["check", example("rp2.txt")])
        self.assertEqual(code, 3)
        self.assertIn("not valid JSON", err)

    def test_check_extra_argument(self):
        code, out, err = run(["check", "a", "b"])
        self.assertEqual(code, 3)
        self.assertIn("unrecognized arguments: b", err)

    def test_pipe_json_into_check(self):
        code, out, err = run(["bars", example("torus.txt"), "--json"])
        cert_text = out
        code, out, err = run(["check"], stdin=cert_text)
        self.assertEqual(code, 0)
        self.assertIn("certificate: persistent homology over F_2 of 42 simplices", out)
        self.assertTrue(out.endswith("  ok\n"))


class GenCommandTests(unittest.TestCase):
    def test_each_kind(self):
        cases = [
            (["gen", "--kind", "simplex", "--vertices", "3"], generate("simplex", vertices=3)),
            (["gen", "--kind", "sphere", "--dim", "3"], generate("sphere", dim=3)),
            (["gen", "--kind", "circle", "--vertices", "5"], generate("circle", vertices=5)),
            (["gen", "--kind", "torus"], generate("torus")),
            (["gen", "--kind", "rp2"], generate("rp2")),
            (["gen", "--kind", "grid", "--rows", "2", "--cols", "3"], generate("grid", rows=2, cols=3)),
            (["gen", "--kind", "points", "--seed", "3", "--points", "3"], generate("points", seed=3, points=3)),
        ]
        for args, expected in cases:
            code, out, err = run(args)
            self.assertEqual((code, err), (0, ""), args)
            self.assertEqual(out, expected, args)

    def test_default_kind(self):
        code, out, err = run(["gen"])
        self.assertEqual(code, 0)
        self.assertEqual(out, generate("simplex"))

    def test_generated_text_pipes_into_bars(self):
        for args in (
            ["gen", "--kind", "torus"],
            ["gen", "--kind", "rp2"],
            ["gen", "--kind", "grid", "--rows", "2", "--cols", "2"],
            ["gen", "--kind", "points", "--seed", "1", "--points", "4"],
            ["gen", "--kind", "sphere", "--dim", "2"],
        ):
            text = run(args)[1]
            code, out, err = run(["bars", "-"], stdin=text)
            self.assertEqual((code, err), (0, ""), args)
            self.assertTrue(out.startswith("persistent homology"), args)

    def test_generator_errors(self):
        cases = [
            (["gen", "--kind", "sphere", "--dim", "9"], "sphere dim must be between 1 and 4, got 9"),
            (["gen", "--kind", "simplex", "--vertices", "9"], "simplex needs between 1 and 6 vertices, got 9"),
            (["gen", "--kind", "grid", "--rows", "9"], "grid rows must be between 2 and 6, got 9"),
            (["gen", "--kind", "points", "--points", "1"], "points must be between 2 and 9, got 1"),
            (["gen", "--kind", "circle", "--vertices", "2"], "circle needs between 3 and 100 vertices, got 2"),
        ]
        for args, needle in cases:
            code, out, err = run(args)
            self.assertEqual(code, 3, args)
            self.assertEqual(out, "", args)
            self.assertIn(needle, err, args)
            self.assertTrue(err.startswith("betti: error: "), args)

    def test_unknown_kind(self):
        code, out, err = run(["gen", "--kind", "nope"])
        self.assertEqual(code, 3)
        self.assertIn("invalid choice", err)


class ExamplesTests(unittest.TestCase):
    def test_examples_exist(self):
        names = sorted(os.listdir(EXAMPLES))
        self.assertEqual(
            names,
            ["cloud.txt", "flag.txt", "grid.txt", "rp2.txt", "torus.txt", "triangle.txt"],
        )

    def test_examples_parse(self):
        for name in os.listdir(EXAMPLES):
            with open(os.path.join(EXAMPLES, name), encoding="utf-8") as handle:
                filtration = parse_filtration(handle.read())
            self.assertGreater(len(filtration.simplices), 0, name)


if __name__ == "__main__":
    unittest.main()
