import unittest

from betti.errors import InputError
from betti.field import check_prime, inverse, is_prime


class PrimalityTests(unittest.TestCase):
    def test_small_primes(self):
        primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 97, 101, 997, 7919]
        for p in primes:
            self.assertTrue(is_prime(p), p)

    def test_small_composites(self):
        for n in (-7, -1, 0, 1, 4, 6, 8, 9, 15, 21, 25, 49, 91, 121, 1001, 7917):
            self.assertFalse(is_prime(n), n)

    def test_carmichael_numbers_are_composite(self):
        for n in (561, 1105, 1729, 2465, 2821, 6601, 8911, 10585, 15841, 29341):
            self.assertFalse(is_prime(n), n)

    def test_large_primes(self):
        for p in (2 ** 31 - 1, 2 ** 61 - 1, 2 ** 64 - 59, 10 ** 18 + 3, 32416190071):
            self.assertTrue(is_prime(p), p)

    def test_large_composites(self):
        for n in (2 ** 61 - 3, (2 ** 31 - 1) * 3, (10 ** 9 + 7) * (10 ** 9 + 9), 2 ** 64 - 58, 2 ** 64):
            self.assertFalse(is_prime(n), n)

    def test_bool_and_non_integers(self):
        self.assertFalse(is_prime(True))
        self.assertFalse(is_prime(False))
        self.assertFalse(is_prime(2.0))
        self.assertFalse(is_prime("3"))
        self.assertFalse(is_prime(None))

    def test_check_prime_returns_value(self):
        self.assertEqual(check_prime(2), 2)
        self.assertEqual(check_prime(7919), 7919)

    def test_check_prime_rejects(self):
        for bad in (1, 0, -3, 4, 561, "3", 2.5, True, None):
            with self.assertRaises(InputError) as ctx:
                check_prime(bad)
            self.assertIn("the coefficient prime must be a prime number", str(ctx.exception))


class InverseTests(unittest.TestCase):
    def test_inverse_mod_two(self):
        self.assertEqual(inverse(1, 2), 1)

    def test_inverse_mod_odd_primes(self):
        for p in (3, 5, 7, 11, 101):
            for a in range(1, p):
                self.assertEqual(a * inverse(a, p) % p, 1, (a, p))

    def test_inverse_reduces_input_first(self):
        self.assertEqual(inverse(8, 5), inverse(3, 5))
        self.assertEqual(inverse(-1, 7), 6)

    def test_zero_has_no_inverse(self):
        for p in (2, 3, 7):
            with self.assertRaises(ZeroDivisionError):
                inverse(0, p)
            with self.assertRaises(ZeroDivisionError):
                inverse(p, p)

    def test_big_prime(self):
        p = 2 ** 61 - 1
        self.assertEqual(inverse(123456789, p) * 123456789 % p, 1)


if __name__ == "__main__":
    unittest.main()
