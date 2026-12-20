"""The command line: six verbs and four exit codes.

Exit codes
  0  the command produced its answer; for `check`, the certificate survived
  1  `check` found a problem in a well-formed certificate
  2  an invariant inside betti broke
  3  the input is not a complex or certificate, a file cannot be read, or
     the command line itself is wrong
"""

from __future__ import annotations

import argparse
import json
import sys

from . import __version__, report
from .demo import run_demo
from .errors import InputError, InternalError
from .field import check_prime
from .oracle import verify
from .parse import parse_filtration
from .reduce import reduce_filtration
from .simplex import parse_rational
from .synth import GEN_KINDS, generate


class _Parser(argparse.ArgumentParser):
    def error(self, message):
        raise InputError(message)


def _force_utf8():
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass


def _label(path):
    return "<stdin>" if path == "-" else path


def _read_text(path, what):
    if path == "-":
        try:
            return sys.stdin.read()
        except OSError as exc:
            raise InputError(f"cannot read standard input: {exc}") from None
    try:
        with open(path, "r", encoding="utf-8-sig") as handle:
            return handle.read()
    except OSError as exc:
        reason = exc.strerror or str(exc)
        raise InputError(f"cannot read {what}: {reason}", path) from None
    except UnicodeDecodeError:
        raise InputError(f"cannot read {what}: not UTF-8 text", path) from None


def _parse_certificate(path):
    label = _label(path)
    text = _read_text(path, "certificate")
    try:
        return json.loads(text)
    except json.JSONDecodeError as exc:
        raise InputError(
            f"not valid JSON: {exc.msg} (line {exc.lineno})", label
        ) from None


def _emit(text):
    sys.stdout.write(text + "\n")


def _read_complex(path, max_dim):
    return parse_filtration(_read_text(path, "complex"), _label(path), max_dim=max_dim)


def _cmd_bars(args):
    if args.at is not None and args.json:
        raise InputError("--at cannot be combined with --json")
    check_prime(args.prime)
    t = None
    if args.at is not None:
        t = parse_rational(args.at, "--at")
    reduction = reduce_filtration(_read_complex(args.file, args.dim), args.prime)
    if args.json:
        _emit(report.json_text(report.cert_persistence(reduction)))
    elif t is not None:
        for line in report.sublevel_lines(reduction, t):
            _emit(line)
    else:
        for line in report.bars_lines(reduction):
            _emit(line)
    return 0


def _cmd_homology(args):
    check_prime(args.prime)
    reduction = reduce_filtration(_read_complex(args.file, args.dim), args.prime)
    if args.json:
        _emit(report.json_text(report.cert_persistence(reduction)))
    else:
        for line in report.homology_lines(reduction):
            _emit(line)
    return 0


def _cmd_check(args):
    label = _label(args.cert)
    cert = _parse_certificate(args.cert)
    try:
        problems = verify(cert)
    except InputError as exc:
        if exc.where:
            raise
        raise InputError(exc.message, label) from None
    claim = cert.get("claim") if isinstance(cert, dict) else None
    if args.json:
        _emit(report.json_text({"claim": claim, "ok": not problems, "problems": problems}))
    else:
        for line in report.check_lines(cert, problems):
            _emit(line)
    return 0 if not problems else 1


def _cmd_gen(args):
    text = generate(
        args.kind,
        vertices=args.vertices,
        dim=args.dim,
        rows=args.rows,
        cols=args.cols,
        seed=args.seed,
        points=args.points,
    )
    try:
        parse_filtration(text)
    except InputError as exc:
        raise InternalError(f"generated complex did not parse: {exc}") from None
    sys.stdout.write(text)
    return 0


def _cmd_demo(args):
    for line in run_demo():
        _emit(line)
    return 0


def _cmd_version(args):
    _emit(f"betti {__version__}")
    return 0


def _build_parser():
    parser = _Parser(
        prog="betti",
        description=(
            "Exact persistent homology on filtered simplicial complexes over a "
            "prime field, with barcodes and a reduction certificate checked by "
            "an independent oracle."
        ),
    )
    sub = parser.add_subparsers(dest="verb", metavar="command")

    p = sub.add_parser("bars", help="persistent barcodes of a filtered complex")
    p.add_argument("file", help="complex file, or - for standard input")
    p.add_argument("--prime", type=int, default=2, help="coefficient prime (default 2)")
    p.add_argument("--at", metavar="T", help="print Betti numbers of the sublevel set at T")
    p.add_argument("--dim", type=int, default=3, help="highest dimension kept for flag files (default 3)")
    p.add_argument("--json", action="store_true", help="print a checkable certificate")
    p.set_defaults(handler=_cmd_bars)

    p = sub.add_parser("homology", help="Betti numbers of the whole complex over F_p")
    p.add_argument("file", help="complex file, or - for standard input")
    p.add_argument("--prime", type=int, default=2, help="coefficient prime (default 2)")
    p.add_argument("--dim", type=int, default=3, help="highest dimension kept for flag files (default 3)")
    p.add_argument("--json", action="store_true", help="print a checkable certificate")
    p.set_defaults(handler=_cmd_homology)

    p = sub.add_parser("check", help="verify a JSON certificate with the independent oracle")
    p.add_argument("cert", nargs="?", default="-", help="path to a certificate, or - for standard input (default)")
    p.add_argument("--json", action="store_true", help="print the verdict as JSON")
    p.set_defaults(handler=_cmd_check)

    p = sub.add_parser("gen", help="write a deterministic complex file")
    p.add_argument("--kind", choices=GEN_KINDS, default="simplex", help="which space to generate")
    p.add_argument("--vertices", type=int, default=4, help="vertex count for simplex and circle")
    p.add_argument("--dim", type=int, default=2, help="sphere dimension for sphere")
    p.add_argument("--rows", type=int, default=3, help="grid rows")
    p.add_argument("--cols", type=int, default=3, help="grid columns")
    p.add_argument("--seed", type=int, default=1, help="random seed for points")
    p.add_argument("--points", type=int, default=6, help="point count for points")
    p.set_defaults(handler=_cmd_gen)

    p = sub.add_parser("demo", help="run the seven checked claims")
    p.set_defaults(handler=_cmd_demo)

    p = sub.add_parser("version", help="print the version")
    p.set_defaults(handler=_cmd_version)

    return parser


def _run(argv):
    parser = _build_parser()
    args = parser.parse_args(argv)
    if not getattr(args, "verb", None):
        raise InputError(
            "no command given; try 'betti --help' (commands: bars, homology, "
            "check, gen, demo, version)"
        )
    return args.handler(args)


def main(argv=None):
    _force_utf8()
    if argv is None:
        argv = sys.argv[1:]
    try:
        return _run(argv)
    except InputError as exc:
        print(f"betti: error: {exc}", file=sys.stderr)
        return 3
    except InternalError as exc:
        print(f"betti: internal error: {exc}", file=sys.stderr)
        return 2
    except SystemExit as exc:
        code = exc.code
        if code is None:
            return 0
        return code if isinstance(code, int) else 1
    except BrokenPipeError:
        return 0
