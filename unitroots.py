"""Verified modular roots of units when the exponent is invertible."""

from math import gcd, lcm


def unit_root(value: int, exponent: int, modulus: int, period_multiple: int) -> int:
    """Return a verified e-th root of a unit modulo m.

    A multiple of the unit-group exponent, such as Euler's totient, makes
    this complete whenever gcd(e, period_multiple) == 1. The supplied
    multiple is not inferred or factored. The returned root is checked.
    """
    if modulus < 2 or exponent < 1 or period_multiple < 1:
        raise ValueError("require modulus >= 2 and positive exponent and period")
    value %= modulus
    if gcd(value, modulus) != 1:
        raise ValueError("value must be a unit modulo modulus")
    if gcd(exponent, period_multiple) != 1:
        raise ValueError("exponent is not invertible modulo the supplied period")
    root = pow(value, pow(exponent, -1, period_multiple), modulus)
    if pow(root, exponent, modulus) != value:
        raise ValueError("the supplied period does not certify a root of this value")
    return root


def crt(congruences):
    """Merge (residue, modulus) pairs, including compatible shared factors.

    Return the canonical residue and least common multiple. Empty input
    returns (0, 1). Incompatible constraints raise ValueError.
    """
    residue, modulus = 0, 1
    for target, other in congruences:
        if other < 1:
            raise ValueError("congruence modulus must be positive")
        shared = gcd(modulus, other)
        delta = target - residue
        if delta % shared:
            raise ValueError("incompatible congruences")
        step_modulus = other // shared
        step = 0 if step_modulus == 1 else (
            (delta // shared) * pow(modulus // shared, -1, step_modulus)
        ) % step_modulus
        new_modulus = lcm(modulus, other)
        residue = (residue + modulus * step) % new_modulus
        modulus = new_modulus
    return residue, modulus


def local_unit_roots(value, exponent, components):
    """Root each (modulus, period_multiple), then merge and verify by CRT."""
    parts = [(unit_root(value, exponent, modulus, period), modulus)
             for modulus, period in components]
    root, modulus = crt(parts)
    if not parts:
        raise ValueError("at least one component is required")
    if pow(root, exponent, modulus) != value % modulus:
        raise ValueError("merged root failed verification")
    return root, modulus
