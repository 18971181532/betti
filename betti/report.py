"""Certificates, JSON rendering and the text output of every command."""

from __future__ import annotations

import json
from fractions import Fraction

from .reduce import bar_text as _bar_text
from .simplex import format_rational

_ART_WIDTH = 24
_CHECK_NOTE = (
    "V is unit upper triangular, dV = R, the pivots are distinct and below the "
    "diagonal, and the barcodes follow from the pivots"
)


def plural(count, singular, plural_form=None):
    if count == 1:
        return f"1 {singular}"
    return f"{count} {plural_form or singular + 's'}"


# -- certificates -----------------------------------------------------------


def cert_persistence(reduction):
    """The JSON-ready certificate for a Reduction."""
    groups = []
    table = reduction.bars_by_dim()
    for dim in range(reduction.max_dim + 1):
        bars = table[dim]
        if not bars:
            continue
        groups.append(
            {
                "dim": dim,
                "bars": [
                    [
                        format_rational(bar.birth),
                        None if bar.death is None else format_rational(bar.death),
                    ]
                    for bar in bars
                ],
            }
        )
    return {
        "claim": "persistence",
        "prime": reduction.prime,
        "simplices": [list(s) for s in reduction.simplices],
        "values": [format_rational(v) for v in reduction.values],
        "reduce": [
            {
                "r": [[i, c] for i, c in sorted(r.items())],
                "v": [[i, c] for i, c in sorted(v.items())],
            }
            for r, v in zip(reduction.columns_r, reduction.columns_v)
        ],
        "barcodes": groups,
    }


def _is_scalar(value):
    return value is None or isinstance(value, (bool, int, str))


def _flat(value):
    if _is_scalar(value):
        return True
    if isinstance(value, list):
        return all(
            _is_scalar(item)
            or (isinstance(item, list) and all(_is_scalar(inner) for inner in item))
            for item in value
        )
    return False


def _render(value, indent=0):
    pad = "  " * indent
    if _is_scalar(value):
        return json.dumps(value, ensure_ascii=True)
    if isinstance(value, list):
        if not value:
            return "[]"
        if _flat(value) and len(json.dumps(value)) <= 72:
            return json.dumps(value, ensure_ascii=True)
        rows = [pad + "  " + _render(item, indent + 1) for item in value]
        return "[\n" + ",\n".join(rows) + "\n" + pad + "]"
    if isinstance(value, dict):
        if not value:
            return "{}"
        rows = [
            pad + "  " + json.dumps(key, ensure_ascii=True) + ": " + _render(item, indent + 1)
            for key, item in value.items()
        ]
        return "{\n" + ",\n".join(rows) + "\n" + pad + "}"
    return json.dumps(value, ensure_ascii=True)


def json_text(value):
    return _render(value, 0)


# -- persistence output -----------------------------------------------------


def _art(bar, vmin, vmax, width=_ART_WIDTH):
    if vmax == vmin:
        return "#" * width

    def pos(value):
        return int((value - vmin) * width / (vmax - vmin))

    start = min(max(pos(bar.birth), 0), width - 1)
    if bar.death is None:
        end = width
    else:
        end = min(max(pos(bar.death), start + 1), width)
    return " " * start + "#" * (end - start)


def bars_lines(reduction):
    values = reduction.values
    vmin, vmax = min(values), max(values)
    header = (
        f"persistent homology over F_{reduction.prime}: "
        f"{plural(len(reduction.simplices), 'simplex', 'simplices')}, "
        f"dimensions 0..{reduction.max_dim}, values "
        f"{format_rational(vmin)} .. {format_rational(vmax)}"
    )
    lines = [header]
    width = max((len(_bar_text(bar)) for bar in reduction.barcodes), default=0)
    table = reduction.bars_by_dim()
    for dim in range(reduction.max_dim + 1):
        bars = table[dim]
        if not bars:
            continue
        lines.append(f"dimension {dim}: {plural(len(bars), 'bar')}")
        for bar in bars:
            text = _bar_text(bar)
            lines.append(f"  {text:<{width}}  {_art(bar, vmin, vmax)}")
    return lines


def _betti_block(counts, max_dim):
    return [f"  H_{dim} = {counts[dim]}" for dim in range(max_dim + 1)]


def homology_lines(reduction):
    header = (
        f"homology over F_{reduction.prime}: "
        f"{plural(len(reduction.simplices), 'simplex', 'simplices')} on "
        f"{plural(len(reduction.vertices), 'vertex', 'vertices')}"
    )
    return [header] + _betti_block(reduction.betti(), reduction.max_dim)


def sublevel_lines(reduction, t):
    t = Fraction(t)
    header = f"sublevel set at t = {format_rational(t)} over F_{reduction.prime}"
    return [header] + _betti_block(reduction.betti_at(t), reduction.max_dim)


# -- check output -----------------------------------------------------------


def check_target(cert):
    try:
        prime = cert["prime"]
        count = len(cert["simplices"])
    except (KeyError, TypeError):
        return "persistence certificate"
    if isinstance(prime, bool) or not isinstance(prime, int):
        return "persistence certificate"
    return (
        f"persistent homology over F_{prime} of "
        f"{plural(count, 'simplex', 'simplices')}"
    )


def check_lines(cert, problems):
    lines = [f"certificate: {check_target(cert)}"]
    if problems:
        lines.extend(f"  problem: {problem}" for problem in problems)
        lines.append(f"  {plural(len(problems), 'problem')}")
    else:
        lines.append(f"  {_CHECK_NOTE}")
        lines.append("  ok")
    return lines
