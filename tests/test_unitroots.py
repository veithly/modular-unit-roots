import random
import unittest
from math import gcd, lcm
from unitroots import crt, local_unit_roots, unit_root


def phi(m):
    return sum(gcd(i, m) == 1 for i in range(m))


class UnitRootsTests(unittest.TestCase):
    def test_exhaustive_unique_roots(self):
        for m in range(2, 110):
            period = phi(m)
            units = [x for x in range(m) if gcd(x, m) == 1]
            for exponent in range(1, 20):
                if gcd(exponent, period) != 1:
                    continue
                direct = {pow(x, exponent, m): x for x in units}
                self.assertEqual(len(direct), len(units))
                for v, x in direct.items():
                    self.assertEqual(unit_root(v, exponent, m, period), x)

    def test_random_generalized_crt_against_search(self):
        rng = random.Random(917801)
        for _ in range(600):
            a, b = rng.randint(1, 25), rng.randint(1, 25)
            x, y = rng.randint(-50, 50), rng.randint(-50, 50)
            m = lcm(a, b)
            witnesses = [z for z in range(m) if z % a == x % a and z % b == y % b]
            if not witnesses:
                with self.assertRaises(ValueError):
                    crt([(x, a), (y, b)])
            else:
                self.assertEqual(crt([(x, a), (y, b)]), (witnesses[0], m))

    def test_large_components(self):
        pairs = [(2**190, 2**189), (3**145, 2 * 3**144), (5**100, 4 * 5**99)]
        x, modulus = local_unit_roots(-29, 17, pairs)
        self.assertGreater(modulus.bit_length(), 600)
        self.assertEqual(pow(x, 17, modulus), (-29) % modulus)

    def test_errors_and_edge_moduli(self):
        self.assertEqual(crt([]), (0, 1))
        self.assertEqual(crt([(42, 1), (-3, 7)]), (4, 7))
        self.assertEqual(unit_root(5, 7, 2, 1), 1)
        for args in [(0, 3, 7, 6), (2, 2, 7, 6), (2, 3, 7, 5), (2, 0, 7, 6), (2, 1, 1, 1)]:
            with self.assertRaises(ValueError):
                unit_root(*args)
        with self.assertRaises(ValueError):
            crt([(1, 0)])
        with self.assertRaises(ValueError):
            local_unit_roots(1, 1, [])
