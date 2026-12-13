# Modular unit roots

Find an e-th root of an invertible residue modulo m when e has an
inverse modulo a known multiple of the unit group's exponent. Combine
local roots and congruences without factoring a large modulus.

```python
from unitroots import local_unit_roots

root, modulus = local_unit_roots(11, 7, [(32, 16), (81, 54)])
assert pow(root, 7, modulus) == 11
```

- `unit_root(value, exponent, modulus, period_multiple)` checks that the
  input is a unit, inverts the exponent, and verifies the result.
- `crt([(residue, modulus), ...])` accepts compatible overlapping
  moduli and reports inconsistent constraints.
- `local_unit_roots(value, exponent, components)` takes pairs of
  component modulus and period multiple.

A valid period multiple (for example Euler's totient) and invertible
exponent guarantee the unique root. The library does not factor
moduli, infer periods, or enumerate arbitrary non-unit roots.
Python 3.9+, standard library only. No constant-time guarantee.

Run tests with `python3 -m unittest discover -s tests -v`.
