"""Arithmetic in a prime field F_p.

Everything in betti is computed over F_p for a prime p (2 by default).  The
coefficients that matter to homology live in the prime field: the choice of p
can change Betti numbers when the integral homology has torsion, and the demo
shows exactly that on the real projective plane.
"""

from __future__ import annotations

from .errors import InputError

# Deterministic Miller-Rabin bases for every n < 2**64.
_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n):
    """Exact primality for integers below 2**64 (and cheap rejection above)."""
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:
        return False
    for p in _BASES:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def check_prime(p):
    """Return p after checking it is a prime, or raise InputError."""
    if isinstance(p, bool) or not isinstance(p, int) or not is_prime(p):
        raise InputError(f"the coefficient prime must be a prime number, got {p!r}")
    return p


def inverse(a, p):
    """Multiplicative inverse of a modulo the prime p."""
    a %= p
    if a == 0:
        raise ZeroDivisionError("0 has no inverse modulo p")
    return pow(a, p - 2, p)
