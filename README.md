# betti

[![tests](https://github.com/18971181532/betti/actions/workflows/tests.yml/badge.svg)](https://github.com/18971181532/betti/actions/workflows/tests.yml)

**Exact persistent homology on filtered simplicial complexes — barcodes, Betti numbers, and a column-reduction certificate that a second implementation tries to refute.**

`betti` computes persistent homology over a prime field F_p (p = 2 by default) from exact rational filtration values. Every boundary column is reduced over F_p, and the reduced matrix `R` together with the tracked upper-triangular matrix `V` (`R = dV`) is exported as a JSON **certificate**. `betti check` re-verifies that certificate with an **independent oracle** (`oracle.py`) that shares no arithmetic with the solver: its own rational parser, primality test, boundary operator, sparse vectors and modular inverse.

There are three filtration readers — explicit values, lower-star and weighted flag — no runtime dependencies, and no floating point anywhere. Decimal inputs are converted exactly to `fractions.Fraction`, never rounded.

![The betti pipeline](docs/pipeline.svg)

## What it computes

Every output below is a real run on the files in [`examples/`](examples).

| Operation | Command | Measured result |
| --- | --- | --- |
| Persistent barcodes | `bars examples/triangle.txt` | 7 simplices; `H_0`: `[0, 1)`, `[0, 1)`, `[0, inf)`; `H_1`: `[1, 2)` |
| Homology of a complex | `homology examples/torus.txt` | 42 simplices on 7 vertices; `H_0 = 1, H_1 = 2, H_2 = 1` |
| Coefficient field | `homology examples/rp2.txt` and `--prime 3` | over `F_2`: `1, 1, 1`; over `F_3`: `1, 0, 0` (2-torsion of `H_1(RP^2)` is visible only in characteristic 2) |
| Sublevel-set Betti numbers | `bars examples/triangle.txt --at 3/2` | `H_0 = 1, H_1 = 1, H_2 = 0` |
| Lower-star mesh | `bars examples/grid.txt` | 47 simplices (12 vertices, 23 edges, 12 triangles); bars `[0, 1)`, `[0, inf)`, `[1/2, 2)`, `[5/2, 3)` |
| Weighted flag complex | `bars examples/flag.txt` | 4-cycle closed at 4 by `[4, 5)`, filled by the diagonal at 5; `H_0`: `[0, 1)`, `[0, 2)`, `[0, 3)`, `[0, inf)` |
| Point cloud | `bars examples/cloud.txt --dim 2` | 6 points (seed 11), 41 simplices; Betti numbers `(1, 0, 10)`; `H_1` bar `[9, 10)` |
| Certificate | `bars examples/triangle.txt --json > cert.json && betti check cert.json` | `ok`, exit 0; a tampered certificate prints 2 problems and exits 1 |
| Deterministic generator | `gen --kind grid --rows 2 --cols 2` | `star` file with 4 `value` lines and 2 triangles |
| Self-checking demo | `demo` | seven claims, each recomputed and verified while it runs: `all 7 claims hold` |

## Requirements and installation

* **Python 3.10 or newer** (tested on 3.10, 3.11, 3.12 and 3.13).
* **Zero runtime dependencies** — only the standard library (`argparse`, `collections`, `dataclasses`, `fractions`, `json`, `re`, `sys`).
* No network access, no environment variables, no configuration files.

Run in place, without installing anything:

```console
$ git clone https://github.com/18971181532/betti.git
$ cd betti
$ python -m betti version
betti 1.0.0
```

Or install the package (distribution name `betti-homology`, import name `betti`, console script `betti`):

```console
$ python -m pip install .
$ betti version
betti 1.0.0
```

## Usage

### Persistent barcodes

```console
$ python -m betti bars examples/triangle.txt
persistent homology over F_2: 7 simplices, dimensions 0..2, values 0 .. 2
dimension 0: 3 bars
  [0, 1)    ############
  [0, 1)    ############
  [0, inf)  ########################
dimension 1: 1 bar
  [1, 2)                ############
```

`examples/triangle.txt` lists three vertices at value 0, the three edges at 1 and the triangle at 2. A component is born with each vertex, two of them die when the edges merge them, and the edge `0-2` closes a loop at 1 that the face kills at 2. Each bar `[birth, death)` is drawn on a 24-column track that spans the smallest to the largest filtration value; infinite bars run to the end. Zero-length intervals (a class born and killed at the same value) are not listed. `[birth, inf)` is written for intervals that never die.

### The coefficient field matters

```console
$ python -m betti homology examples/rp2.txt
homology over F_2: 31 simplices on 6 vertices
  H_0 = 1
  H_1 = 1
  H_2 = 1
$ python -m betti homology examples/rp2.txt --prime 3
homology over F_3: 31 simplices on 6 vertices
  H_0 = 1
  H_1 = 0
  H_2 = 0
```

`examples/rp2.txt` is the 6-vertex triangulation of the real projective plane (6 vertices, 15 edges, 10 triangles). Its integral homology is `H_1 = Z/2`, `H_2 = 0`; by the universal coefficient theorem, over `F_2` the Betti numbers are `1, 1, 1`, while over `F_3` they are `1, 0, 0`. `homology` and `bars --prime` accept any prime `p` and always compute over `F_p` — they never assume characteristic 2.

```console
$ python -m betti homology examples/torus.txt
homology over F_2: 42 simplices on 7 vertices
  H_0 = 1
  H_1 = 2
  H_2 = 1
```

The 7-vertex torus in `examples/torus.txt` gives `1, 2, 1` over every prime (checked over 2, 3 and 5 in the test suite).

### Betti numbers of a sublevel set

```console
$ python -m betti bars examples/triangle.txt --at 1/2
sublevel set at t = 1/2 over F_2
  H_0 = 3
  H_1 = 0
  H_2 = 0
$ python -m betti bars examples/triangle.txt --at 3/2
sublevel set at t = 3/2 over F_2
  H_0 = 1
  H_1 = 1
  H_2 = 0
```

`--at T` prints the Betti numbers of the sublevel set `{value <= T}`: a bar is counted when `birth <= T < death`. `T` is any rational understood by the input format (`1/2`, `1.5`, `3`). `--at` cannot be combined with `--json`.

### Lower-star and weighted flag filtrations

```console
$ python -m betti bars examples/grid.txt
persistent homology over F_2: 47 simplices, dimensions 0..2, values 0 .. 3
dimension 0: 3 bars
  [0, 1)    ########
  [0, inf)  ########################
  [1/2, 2)      ############
dimension 1: 1 bar
  [5/2, 3)                      ####
```

`examples/grid.txt` is a `star` file: a triangulated 3 x 4 grid with vertex heights `h(r, c) = ((3r + 5c) mod 7) / 2`. In a lower-star filtration a simplex enters when its highest vertex does, so `value(simplex) = max` over its vertices. Here the mesh is a disc, so the final Betti numbers are `1, 0, 0` (Euler characteristic 1) and the single `H_1` bar `[5/2, 3)` is the one hole that opens and is filled inside the mesh.

```console
$ python -m betti bars examples/flag.txt
persistent homology over F_2: 11 simplices, dimensions 0..2, values 0 .. 5
dimension 0: 4 bars
  [0, 1)    ####
  [0, 2)    #########
  [0, 3)    ##############
  [0, inf)  ########################
dimension 1: 1 bar
  [4, 5)                       #####
```

`examples/flag.txt` is a `flag` file: a graph with rational edge weights; its simplices are the cliques of the graph, and `value(simplex)` is the largest weight among its vertices and edges (all weights must be nonnegative; vertex weights default to 0). The 4-cycle closes at 4 (birth of `H_1`) and the diagonal `0-2` at 5 adds the two triangles that fill it.

### Point clouds and the dimension cap

```console
$ python -m betti bars examples/cloud.txt --dim 2
persistent homology over F_2: 41 simplices, dimensions 0..2, values 0 .. 17
dimension 0: 6 bars
  [0, 1)     #
  [0, 1)     #
  [0, 1)     #
  [0, 1)     #
  [0, 9)     ############
  [0, inf)   ########################
dimension 1: 1 bar
  [9, 10)                ##
dimension 2: 10 bars
  [5, inf)          #################
  [10, inf)                ##########
  [10, inf)                ##########
  [13, inf)                    ######
  [13, inf)                    ######
  [16, inf)                        ##
  [16, inf)                        ##
  [17, inf)                         #
  [17, inf)                         #
  [17, inf)                         #
```

`examples/cloud.txt` is a `flag` file produced from six integer points (seed 11) whose complete graph is weighted by squared Euclidean distance. A flag file fixes no dimension cap; `--dim D` (default 3) keeps cliques up to `D+1` vertices. Raising the cap to 3 on this cloud gives 56 simplices and Betti numbers `1, 0, 0, 5` (the 3-skeleton of a 5-simplex has `H_3` of rank 5).

### Certificates and the checker

Every answer-producing command takes `--json` and prints a certificate instead of the text report:

```console
$ python -m betti bars examples/triangle.txt --json > cert.json
$ cat cert.json
{
  "claim": "persistence",
  "prime": 2,
  "simplices": [[0], [1], [2], [0, 1], [0, 2], [1, 2], [0, 1, 2]],
  "values": ["0", "0", "0", "1", "1", "1", "2"],
  "reduce": [
    {
      "r": [],
      "v": [[0, 1]]
    },
    {
      "r": [],
      "v": [[1, 1]]
    },
    {
      "r": [],
      "v": [[2, 1]]
    },
    {
      "r": [[0, 1], [1, 1]],
      "v": [[3, 1]]
    },
    {
      "r": [[0, 1], [2, 1]],
      "v": [[4, 1]]
    },
    {
      "r": [],
      "v": [[3, 1], [4, 1], [5, 1]]
    },
    {
      "r": [[3, 1], [4, 1], [5, 1]],
      "v": [[6, 1]]
    }
  ],
  "barcodes": [
    {
      "dim": 0,
      "bars": [["0", "1"], ["0", "1"], ["0", null]]
    },
    {
      "dim": 1,
      "bars": [["1", "2"]]
    }
  ]
}
$ python -m betti check cert.json
certificate: persistent homology over F_2 of 7 simplices
  V is unit upper triangular, dV = R, the pivots are distinct and below the diagonal, and the barcodes follow from the pivots
  ok
```

`check` also reads standard input, so the whole pipeline can be a pipe:

```console
$ python -m betti bars examples/torus.txt --json | python -m betti check
certificate: persistent homology over F_2 of 42 simplices
  V is unit upper triangular, dV = R, the pivots are distinct and below the diagonal, and the barcodes follow from the pivots
  ok
```

A false claim is reported problem by problem, with exit code 1:

```console
$ python -c "import json; c=json.load(open('cert.json')); c['barcodes'][1]['bars'][0][1]='7'; json.dump(c,open('bad.json','w'))"
$ python -m betti check bad.json; echo "exit $?"
certificate: persistent homology over F_2 of 7 simplices
  problem: dimension 1: the reduction gives bar [1, 2), which the certificate omits
  problem: dimension 1: certificate bar [1, 7) is not produced by the reduction
  2 problems
exit 1
$ python -m betti check bad.json --json; echo "exit $?"
{
  "claim": "persistence",
  "ok": false,
  "problems": [
    "dimension 1: the reduction gives bar [1, 2), which the certificate omits",
    "dimension 1: certificate bar [1, 7) is not produced by the reduction"
  ]
}
exit 1
```

#### Certificate fields

| Field | Meaning |
| --- | --- |
| `claim` | always `"persistence"` |
| `prime` | the coefficient prime `p` |
| `simplices` | list of simplices, each a strictly increasing list of nonnegative vertex numbers; listed in the certificate's filtration order |
| `values` | rational strings, parallel to `simplices`; written as `"3"` or `"3/2"` |
| `reduce` | one object per simplex, parallel to `simplices`. Its `r` list is the reduced boundary column `R_j`; its `v` list is the tracked column `V_j`. Each is a list of `[index, coefficient]` pairs sorted by index, with coefficients in `1..p-1`; an empty `r` means the column reduced to zero |
| `barcodes` | one object per dimension that has bars: `{"dim": d, "bars": [[birth, death], ...]}`; `death` is `null` for `[birth, inf)`; bars are sorted by dimension, then birth, then finite death before infinite; zero-length bars are omitted |

`check --json` prints `{"claim": ..., "ok": true|false, "problems": [...]}` and exits 0 or 1. `check` accepts any valid filtration order of the same complex, not only the canonical one that `betti` produces.

#### What the oracle checks

`oracle.py` imports nothing from the rest of `betti` except the error classes. It re-reads every number from the JSON and checks, in this order:

1. **Shape**: the certificate is an object, `claim` is `"persistence"`, all fields exist, `prime` is a prime number, simplices are strictly increasing lists of nonnegative integers, values and barcodes parse as rationals, columns are lists of integer pairs. A violation raises `InputError` (exit 3).
2. **A valid filtered complex**: no simplex appears twice; values are nondecreasing in the listed order; every face of every simplex is listed earlier (closure and face-before-coface). Any failure becomes a problem.
3. **V is unit upper triangular**: column `j` of `V` has coefficient 1 at index `j`, no entry above it, coefficients reduced modulo `p`, and no index listed twice.
4. **`dV = R` column by column**: the oracle computes the boundary of the `V_j` chain itself and compares it with `R_j`, reporting the first index where the two differ.
5. **Echelon form**: every nonempty `R_j` has all indices below `j`; pivots (the largest index in each nonempty column) are distinct across columns; and every pivot column is itself a birth column (`R_i` empty).
6. **Barcodes**: the oracle derives the bars from the pivots — a pair `(i, j)` gives a bar of dimension `dim(simplex_i)` from `values[i]` to `values[j]`, an unpaired birth `j` gives `[values[j], inf)` — drops zero-length bars, and compares the result as a multiset with the claimed `barcodes`, reporting each missing and each extra bar.

## Deterministic generator

`gen` writes a complex file that can be piped straight into `bars -`:

```console
$ python -m betti gen --kind grid --rows 2 --cols 2
star
value 0 0
value 1 5/2
value 2 3/2
value 3 1/2
0 1 3
0 2 3
$ python -m betti gen --kind points --seed 3 --points 3
flag
edge 0 1 16
edge 0 2 0
edge 1 2 16
$ python -m betti gen --kind torus | head -4
0 1 3
0 2 3
1 2 4
1 3 4
```

| `--kind` | Options | What is written |
| --- | --- | --- |
| `simplex` | `--vertices` 1..6 | every nonempty subset of the vertices, one per line (default `--vertices 4`) |
| `sphere` | `--dim` 1..4 | the `d+2` facets of the boundary of a `(d+1)`-simplex (default `--dim 2`) |
| `circle` | `--vertices` 3..100 | the edges of a cycle; the closure rule adds its vertices |
| `torus` | — | the 14 triangles of the 7-vertex torus (vertices Z/7, triangles `{i, i+1, i+3}` and `{i, i+2, i+3}`) |
| `rp2` | — | the 10 triangles of the 6-vertex real projective plane |
| `grid` | `--rows`, `--cols` 2..6 | a `star` file: vertex heights `((3r + 5c) mod 7)/2` and two triangles per cell (default 3 x 3) |
| `points` | `--seed`, `--points` 2..9 | a `flag` file: the complete graph on integer points from the LCG, weighted by squared distance (default `--seed 1`, `--points 6`) |

Random numbers come from a 64-bit linear congruential generator with fixed constants (`state = state * 6364136223846793005 + 1442695040888963407 mod 2^64`, output `state >> 33`), not from the `random` module, so a generated file is byte-identical on every platform and Python version. `gen` re-parses its own output before printing it; a generator bug would surface as an internal error, never as a bad file.

## The demo

```console
$ python -m betti demo
[1/7] torus (7 vertices, 21 edges, 14 triangles): H_0 = 1, H_1 = 2, H_2 = 1 over F_2 and over F_3; Euler characteristic 0 = 1 - 2 + 1; both certificates verified
[2/7] real projective plane (6 vertices, 15 edges, 10 triangles): over F_2 the Betti numbers are 1, 1, 1, but over F_3 they are 1, 0, 0; the 2-torsion of H_1 is only visible in characteristic 2; both certificates verified
[3/7] boundaries of simplices (spheres S^1 to S^4): Betti numbers are 1 at dimensions 0 and d only, Euler characteristic 1 + (-1)^d; all 4 certificates verified; S^1: 6 simplices, Euler 0; S^2: 14 simplices, Euler 2; S^3: 30 simplices, Euler 0; S^4: 62 simplices, Euler 2
[4/7] filtered triangle (vertices at 0, edges at 1, face at 2): H_0 bars [0, 1), [0, 1), [0, inf) and H_1 bar [1, 2); Betti numbers at t = 1/2, 3/2, 5/2 are (3, 0, 0), (1, 1, 0), (1, 0, 0); certificate verified
[5/7] weighted 4-cycle with one diagonal (flag format): H_0 bars [0, 1), [0, 2), [0, 3), [0, inf); the H_1 bar [4, 5) is born when the cycle closes and dies when the diagonal fills it; certificate verified
[6/7] lower-star 3 x 4 grid (12 vertices, 47 simplices): the single H_1 bar is [5/2, 3); final Betti numbers are (1, 0, 0), Euler characteristic 1, and the sublevel set at t = 3/2 has H_0 = 2; certificate verified
[7/7] six seeded points (seed 11, flag complex, 41 simplices): Betti numbers (1, 0, 10) and Euler-Poincare at all 10 distinct thresholds; certificate verified
[7/7] tampering: setting a witness coefficient to 2 is caught as "reduce[6].r has coefficient 2 at index 0, not reduced modulo 2"; claiming death 17 for the H_0 bar [0, 1) is caught because the reduction gives bar [0, 1) and no bar [0, 17)
all 7 claims hold
```

Each claim is asserted against an actual computation; if any assertion failed, `demo` would stop with an internal error (exit 2). The last claim also tampers with a good certificate twice and checks the oracle's exact problem messages.

## Command reference

| Command | Arguments and options | Output |
| --- | --- | --- |
| `bars` | `FILE` or `-`; `--prime P` (default 2); `--at T`; `--dim D` (default 3); `--json` | persistent barcodes with an ASCII bar per interval, or Betti numbers at `T`, or a certificate |
| `homology` | `FILE` or `-`; `--prime P`; `--dim D`; `--json` | Betti numbers of the whole complex over `F_p` (this is the same reduction with all values read as the final level), or a certificate |
| `check` | optional `CERT`, default `-`; `--json` | verdict on a certificate: `ok`, or the list of problems |
| `gen` | `--kind` (default `simplex`); `--vertices`; `--dim`; `--rows`; `--cols`; `--seed`; `--points` | a complex file on standard output |
| `demo` | — | the seven claims and `all 7 claims hold` |
| `version` | — | `betti 1.0.0` |

Every rational option and every input value accepts `3`, `-1/2` or `0.25` (exact). `--dim` is the clique dimension cap for `flag` input in `bars` and `homology`, and the sphere dimension in `gen`.

## Input format

A complex file is UTF-8 text, one record per line. `#` starts a comment; blank lines are ignored. Integers are vertices and must be nonnegative. The first record may be a bare header naming the format; `complex` may also be written explicitly for the default.

**Explicit filtration** (no header or `complex`):

```text
# examples/triangle.txt
0 @ 0
1 @ 0
2 @ 0
0 1 @ 1
1 2 @ 1
0 2 @ 1
0 1 2 @ 2
```

* `v1 v2 ... vk` — a simplex with value 0.
* `v1 v2 ... vk @ t` — a simplex with value `t`. `@` appears at most once and is followed by exactly one value.
* Vertices are given in any order; a simplex may not repeat a vertex.
* A face that is not listed is added automatically with the smallest value among the listed simplices that contain it. A listed face may not sit above a listed coface.

**Lower-star filtration** (header `star`):

```text
star
value 0 0
value 1 5/2
value 2 3/2
value 3 1/2
0 1 3
0 2 3
```

* `value v t` — the value of vertex `v`; each vertex needs at most one such line, and every vertex appearing in a simplex needs one.
* Any other line lists a simplex without a value; its value is the maximum over its vertices. Missing faces are added automatically.

**Weighted flag complex** (header `flag`):

```text
flag
edge 0 1 1
edge 1 2 2
edge 2 3 3
edge 0 3 4
edge 0 2 5
```

* `edge u v w` — an undirected edge with nonnegative rational weight `w`; the same edge listed twice (in either order) is an error, and `u != v`.
* `vertex v w` — an optional nonnegative vertex weight (default 0); a vertex that appears only in `vertex` lines becomes an isolated vertex.
* Simplices are the cliques of the edge graph up to `--dim`; the value of a clique is the largest weight among its vertices and edges.

### Input errors

Malformed input exits 3 and names the place: `file:line:` for line-level errors, `file:` for whole-file or structural ones (`<stdin>` for standard input).

| Input | Message |
| --- | --- |
| `0 x` | `expected a nonnegative integer vertex, got 'x'` |
| `0 -1` | `expected a nonnegative integer vertex, got '-1'` |
| `0 @ x` | `expected a rational number, got 'x'` |
| `0 @ 1/0` | `zero denominator in '1/0'` |
| `0 1 @` or `0 1 @ 1 2` | `'@' must be followed by exactly one filtration value` |
| `@ 1` | `a simplex needs at least one vertex before '@'` |
| `0 @ 1 @ 2` | `'@' may appear only once on a line` |
| `0 1 1` | `vertex 1 appears twice in one simplex` |
| `0 1` on two lines | `simplex {0,1} is listed twice` |
| `0 1 @ 3` and `0 1 2 @ 2` | `simplex {0,1} has value 3 above its coface {0,1,2} with value 2` |
| a header keyword on a later line | `'flag' is only allowed as the first line of a file` |
| empty file or comments only | `a complex file needs at least one simplex line` |
| `star` with `0 1 @ 2` | `simplices in a star file carry no value; write 'value <vertex> <rational>' lines instead` |
| `star` with `value 0` | `a value line reads 'value <vertex> <rational>'` |
| `star` with two `value 0` lines | `vertex 0 is given a value twice` |
| `star` with an unvalued vertex | `vertex 0 has no value (add a 'value 0 <t>' line)` |
| `star` with only `value` lines | `a star file needs at least one simplex line` |
| `flag` with `edge 0 1` | `an edge line reads 'edge <u> <v> <rational>'` |
| `flag` with `vertex 0` | `a vertex line reads 'vertex <v> <rational>'` |
| `flag` with `blah 1 2` | `unknown flag line 'blah'; expected 'edge' or 'vertex'` |
| `flag` with `edge 0 0 1` | `an edge needs two different vertices, got 0 twice` |
| `flag` with a repeated edge | `edge (0, 1) is listed twice` |
| `flag` with a repeated `vertex` line | `vertex 0 is given a weight twice` |
| `flag` with negative weight | `edge (0, 1) has weight -2; weights must be nonnegative` |
| `flag` with no records | `a flag file needs at least one vertex or edge line` |

Command-line errors:

| Situation | Message (after `betti: error: `) | Exit |
| --- | --- | --- |
| no verb | `no command given; try 'betti --help' (commands: bars, homology, check, gen, demo, version)` | 3 |
| unknown verb | `argument command: invalid choice: 'frobnicate' (choose from 'bars', 'homology', 'check', 'gen', 'demo', 'version')` | 3 |
| `bars` without a file | `the following arguments are required: file` | 3 |
| unreadable file | `examples/nope.txt: cannot read complex: No such file or directory` | 3 |
| `--prime 4` | `the coefficient prime must be a prime number, got 4` | 3 |
| `--at abc` | `--at: expected a rational number, got 'abc'` | 3 |
| `--at 1 --json` | `--at cannot be combined with --json` | 3 |
| `check` on non-JSON | `examples/rp2.txt: not valid JSON: Expecting value (line 1)` | 3 |
| `check` on malformed certificate | `<stdin>: certificate has no 'prime' field` | 3 |
| `check` on a false certificate | the problem list (see above) | 1 |
| `gen --kind sphere --dim 9` | `sphere dim must be between 1 and 4, got 9` | 3 |

## Exit codes

| Code | Meaning |
| --- | --- |
| `0` | success; for `check`, the certificate survived |
| `1` | `check` found at least one problem in a well-formed certificate |
| `2` | an internal invariant of `betti` broke, or `demo` failed an assertion; the message starts `betti: internal error:` |
| `3` | the input is not a usable complex or certificate, a file cannot be read, or the command line is wrong |

## Why the checks are enough

For the standard reduction, column `j` of the boundary matrix `D` (the boundary of simplex `sigma_j`, with signs taken modulo `p`) is reduced by adding earlier columns while its pivot (the largest index in its support) is already a pivot of an earlier column. Because the same combination is applied to the identity, the result is a matrix `V`, unit upper triangular, with `R = D V`. The oracle checks exactly three algebraic facts: `V` is unit upper triangular over `F_p` (hence invertible), `R = D V` column by column, and the nonempty columns of `R` have distinct pivots, all below the column index.

These facts already force the barcodes. Since `V` is upper triangular with ones on the diagonal, for every prefix `1..m` the first `m` columns of `R` span the same subspace of `F_p^N` as the first `m` column vectors of `D`. Distinct pivots make the nonempty `R_j` (`j <= m`) an echelon basis of that subspace, so at step `m` the rank grows by one exactly when `R_m` is empty; in that case `sigma_m` creates a new homology class, and when `R_m` is nonzero its pivot `i` is the index of the class that dies at `m` (the dimension of the kernel in dimension `dim(sigma_m)` drops at the same step). Following the prefixes through the filtration gives every birth, death and pairing, hence every bar of positive length. The oracle implements all of this independently — its own boundary operator and sparse vectors — and only trusts the integers it recomputes.

The reduction in `reduce.py` is the plain left-to-right column algorithm without clearing or compression, written for clarity: columns are sparse dictionaries from simplex index to coefficient in `1..p-1`, and the tracked `V` columns are updated with the same sparse scaling routine. A reduced column is nonzero iff the simplex is a death; an infinite bar comes from a birth column that no pivot ever names. The canonical order is by `(value, dimension, vertex tuple)`, so faces precede cofaces at equal value and every run is deterministic.

## Tests

The suite uses only `unittest`:

```console
$ python run_tests.py
```

| Test module | Tests | Covers |
| --- | --- | --- |
| `test_field.py` | 13 | primality (small, Carmichael, 64-bit), modular inverse |
| `test_simplex.py` | 14 | rational parsing/formatting, boundary signs, `dd = 0` |
| `test_filtration.py` | 51 | explicit closure and monotonicity, lower-star, flag cliques, limits |
| `test_parse.py` | 27 | all three formats, comments, line numbers, every rejection |
| `test_reduce.py` | 31 | triangle, torus, RP^2 over F_2/F_3/F_5, spheres, cycles, flag, grid, ordering |
| `test_oracle.py` | 45 | every malformed-certificate error and every tampering branch, exact messages |
| `test_report.py` | 25 | certificate structure, JSON rendering, bar art, check output |
| `test_synth.py` | 35 | LCG outputs, space builders and bounds, generated text round trips |
| `test_cli.py` | 50 | all six verbs, stdin, pipes, exit codes 0/1/2/3, every error text |
| `test_properties.py` | 12 | independent union-find Betti-0, graph formula, Euler-Poincare, cones, relabeling |
| **total** | **303** | `Ran 303 tests ... OK` |

Measured on Windows, Python 3.13.14: `unittest` reports the 303 tests in 1.15 s; the whole `python run_tests.py` process takes about 2.5 s wall including interpreter start-up. The property tests check results against independent implementations (a union-find component count for `H_0`, the cycle-rank formula for graphs, Euler-Poincare at every threshold) rather than against `betti` itself. Continuous integration runs the suite, `demo`, exit-code and JSON checks, and a pip install with the console script on Linux, macOS and Windows across Python 3.10–3.13 (`.github/workflows/tests.yml`).

## Project layout

```text
betti/
├── LICENSE                      MIT
├── README.md
├── pyproject.toml               distribution betti-homology, console script betti
├── run_tests.py                 python run_tests.py
├── .gitignore
├── .gitattributes
├── .github/workflows/tests.yml  3 OS x Python 3.10-3.13
├── betti/                       13 modules, 2,052 lines
│   ├── __init__.py              __version__ = "1.0.0"
│   ├── __main__.py              python -m betti
│   ├── cli.py                   six verbs, four exit codes, stdin support
│   ├── demo.py                  the seven claims
│   ├── errors.py                InputError(message, where), InternalError
│   ├── field.py                 F_p: is_prime (Miller-Rabin), check_prime, inverse
│   ├── simplex.py               parse_rational, format_rational, boundary
│   ├── filtration.py            Filtration; explicit, lower_star, flag builders
│   ├── parse.py                 complex / star / flag text readers
│   ├── reduce.py                Bar, Reduction, reduce_filtration
│   ├── oracle.py                independent verifier (shares no arithmetic)
│   ├── report.py                certificates, json_text, text and art output
│   └── synth.py                 LCG, torus/RP^2/spheres/grid/points, file writers
├── tests/                       10 test modules + support, 2,889 lines with run_tests.py
│   ├── __init__.py
│   ├── support.py
│   └── test_*.py
├── examples/                    6 complex files used throughout this README
│   ├── triangle.txt             3 vertices, 3 edges, 1 face
│   ├── torus.txt                7-vertex torus, 14 triangles
│   ├── rp2.txt                  6-vertex projective plane, 10 triangles
│   ├── grid.txt                 lower-star 3 x 4 triangulated grid
│   ├── flag.txt                 weighted 4-cycle with a diagonal
│   └── cloud.txt                6 seeded points, squared-distance flag complex
└── docs/
    ├── pipeline.svg             figure: inputs -> filtration -> reduction -> certificate -> oracle
    └── identities.svg           figure: the identities checked for a certificate
```

## Design notes and limits

* **Exactness.** Every value is a `Fraction`; every coefficient is a Python `int` reduced modulo a prime. Decimal input is converted exactly (`0.25` is `1/4`). There is no floating point in the package.
* **Field.** `--prime` must be prime (deterministic Miller-Rabin for `n < 2^64`). Betti numbers are computed over `F_p`, not over `Z`; integral torsion is visible only through the dependence on `p`, as the projective-plane example shows.
* **Order.** The solver always reduces in canonical order. The oracle accepts *any* valid filtration order: values nondecreasing, every face before its cofaces, faces present. Swapping equal-value independent simplices in a certificate therefore still verifies.
* **Zero-length bars.** A pair born and killed at the same value is part of the witness (it is still a pivot column) but is omitted from `barcodes` and from the text reports.
* **Flag complexes.** The clique enumeration is exponential in the worst case, as it must be; `flag()` refuses to build more than 5,000 simplices and says so. Weights must be nonnegative rationals. `--dim` defaults to 3 for `bars` and `homology`; `--dim` must be at least 1.
* **Closure completion.** Explicit files add unlisted faces with the smallest value among the listed cofaces; lower-star files add unlisted faces with the vertex-max rule. For the lower-star grid, listing only the triangles would give the diagonal edge the smallest coface value rather than the maximum of its two endpoint heights, so list edges too if the exact lower-star value matters (see `test_properties.py`).
* **Scale.** Plain column reduction with sparse dictionaries is meant for complexes of up to a few hundred simplices — all examples, the demo and the tests run in milliseconds each. There is no clearing, compression or parallelization; the point is a small, checkable witness.
* **Certificate size.** A certificate includes one sparse vector pair per simplex, so it grows like the reduced matrix. The 41-simplex point-cloud certificate is 4,472 characters (288 lines) of JSON; the 7-simplex triangle certificate is 735 characters (46 lines).
* **`gen`.** Output is re-parsed before printing; randomness comes from a fixed LCG so files are identical everywhere.
* **`--at` and `--json`.** They are mutually exclusive; `check` ignores no fields but tolerates unknown extra keys in a certificate object.

## License

MIT — see [LICENSE](LICENSE).
