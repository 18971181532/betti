"""Shared helpers for the test modules."""

from __future__ import annotations

import os
from fractions import Fraction

from betti.filtration import explicit
from betti.oracle import verify
from betti.reduce import reduce_filtration
from betti.report import cert_persistence


def write_file(directory, name, text):
    path = os.path.join(directory, name)
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)
    return path


def certificate(filtration, prime=2):
    return cert_persistence(reduce_filtration(filtration, prime))


def assert_cert_ok(test_case, cert):
    problems = verify(cert)
    test_case.assertEqual(problems, [], f"certificate should verify: {cert}")


def assert_problem(test_case, cert, needle):
    problems = verify(cert)
    test_case.assertTrue(problems, f"expected a problem containing {needle!r}")
    joined = " | ".join(problems)
    test_case.assertIn(needle, joined)
    return problems


def triangle_certificate():
    entries = [
        ((0,), Fraction(0)),
        ((1,), Fraction(0)),
        ((2,), Fraction(0)),
        ((0, 1), Fraction(1)),
        ((1, 2), Fraction(1)),
        ((0, 2), Fraction(1)),
        ((0, 1, 2), Fraction(2)),
    ]
    return certificate(explicit(entries))
