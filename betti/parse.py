"""Reading complex files.

A file is UTF-8 text, one record per line; '#' starts a comment and blank
lines are ignored.  The first record may be a bare header naming the format:

  (no header) or `complex`   explicit filtration
      v1 v2 ... vk             a simplex with value 0
      v1 v2 ... vk @ t         a simplex with value t (t is rational)
  `star`                     lower-star filtration
      value v t                the value of vertex v
      v1 v2 ... vk             a simplex (no value of its own)
  `flag`                     weighted flag complex
      vertex u w               the weight of vertex u (default 0)
      edge u v w               an edge with weight w

Rationals are integers ('3'), fractions ('-1/2') or decimals ('0.25'), all
exact.
"""

from __future__ import annotations

import re

from .errors import InputError
from .filtration import explicit, flag, lower_star
from .simplex import parse_rational

_HEADERS = ("complex", "star", "flag")
_VERTEX = re.compile(r"^[0-9]+$")


def _parse_vertex(token, where):
    if not _VERTEX.match(token):
        raise InputError(f"expected a nonnegative integer vertex, got {token!r}", where)
    return int(token)


def _parse_explicit_line(tokens, where):
    if tokens.count("@") > 1:
        raise InputError("'@' may appear only once on a line", where)
    if "@" in tokens:
        at = tokens.index("@")
        if at != len(tokens) - 2:
            raise InputError("'@' must be followed by exactly one filtration value", where)
        simplex_tokens = tokens[:at]
        value = parse_rational(tokens[at + 1], where)
        if not simplex_tokens:
            raise InputError("a simplex needs at least one vertex before '@'", where)
    else:
        simplex_tokens = tokens
        value = None
    simplex = tuple(_parse_vertex(token, where) for token in simplex_tokens)
    return simplex, value


def parse_filtration(text, source="<text>", max_dim=3):
    """Parse a complex file into a Filtration.  Errors carry file:line."""
    header = "complex"
    body = []
    first = True
    for number, raw in enumerate(text.splitlines(), 1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        tokens = line.split()
        where = f"{source}:{number}"
        if first:
            first = False
            if len(tokens) == 1 and tokens[0] in _HEADERS:
                header = tokens[0]
                continue
        if len(tokens) == 1 and tokens[0] in _HEADERS:
            raise InputError(
                f"{tokens[0]!r} is only allowed as the first line of a file", where
            )
        body.append((tokens, where))

    if header == "complex":
        entries = [_parse_explicit_line(tokens, where) for tokens, where in body]
        if not entries:
            raise InputError("a complex file needs at least one simplex line", source)
        return explicit(entries, where=source)

    if header == "star":
        simplices = []
        vertex_values = {}
        for tokens, where in body:
            if tokens[0] == "value":
                if len(tokens) != 3:
                    raise InputError("a value line reads 'value <vertex> <rational>'", where)
                v = _parse_vertex(tokens[1], where)
                t = parse_rational(tokens[2], where)
                if v in vertex_values:
                    raise InputError(f"vertex {v} is given a value twice", where)
                vertex_values[v] = t
            else:
                if "@" in tokens:
                    raise InputError(
                        "simplices in a star file carry no value; write 'value <vertex> <rational>' lines",
                        where,
                    )
                simplices.append(tuple(_parse_vertex(token, where) for token in tokens))
        if not simplices:
            raise InputError("a star file needs at least one simplex line", source)
        return lower_star(simplices, vertex_values, where=source)

    edges = []
    weights = {}
    for tokens, where in body:
        keyword = tokens[0]
        if keyword == "edge":
            if len(tokens) != 4:
                raise InputError("an edge line reads 'edge <u> <v> <rational>'", where)
            u = _parse_vertex(tokens[1], where)
            v = _parse_vertex(tokens[2], where)
            w = parse_rational(tokens[3], where)
            edges.append((u, v, w))
        elif keyword == "vertex":
            if len(tokens) != 3:
                raise InputError("a vertex line reads 'vertex <v> <rational>'", where)
            v = _parse_vertex(tokens[1], where)
            w = parse_rational(tokens[2], where)
            if v in weights:
                raise InputError(f"vertex {v} is given a weight twice", where)
            weights[v] = w
        else:
            raise InputError(
                f"unknown flag line {keyword!r}; expected 'edge' or 'vertex'", where
            )
    if not edges and not weights:
        raise InputError("a flag file needs at least one vertex or edge line", source)
    return flag(edges, weights, max_dim=max_dim, where=source)
