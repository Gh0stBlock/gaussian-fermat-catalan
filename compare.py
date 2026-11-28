"""Exact offline referee checks. Run with python3 -I compare.py."""

from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, prod


def multiply(z, t):
    x, y = z
    u, v = t
    return x * u - y * v, x * v + y * u


def power(z, n):
    result = (1, 0)
    for _ in range(n):
        result = multiply(result, z)
    return result


def norm(z):
    x, y = z
    return x * x + y * y


def gaussian_gcd(z, t):
    while t != (0, 0):
        den = norm(t)
        x, y = multiply(z, (t[0], -t[1]))
        q = ((2 * x + den) // (2 * den), (2 * y + den) // (2 * den))
        u, v = multiply(q, t)
        rem = (z[0] - u, z[1] - v)
        assert norm(rem) < den
        z, t = t, rem
    return z


def is_prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % d for d in range(3, isqrt(n) + 1, 2))


def signature(triple):
    """Sorted squared lengths of the powered terms; invariant under re-powering."""
    return tuple(sorted(norm((x, y)) ** n for x, y, n in triple))


# Union of the sponsor's main and archive pages and the public MSE/HHKK lists.
# Representatives with a unit cover all choices of exponent on that unit.
GAUSSIAN = {
    "Pegg 2,3,7": [(8, 5, 2), (5, 3, 3), (1, 2, 7)],
    "Pegg 2,3,15": [(20, 9, 2), (1, 8, 3), (1, 1, 15)],
    "Helenius axial": [(0, 5, 3), (0, 3, 7), (34, -34, 2)],
    "Helenius / Zander A": [(49, 306, 2), (1, 2, 7), (27, 37, 3)],
    "Helenius / Zander B": [(44, 83, 2), (31, 39, 3), (5, 2, 7)],
    "Helenius / Veselovsky": [(19, 36, 2), (1, -1, 13), (9, 8, 3)],
    "Helenius 4,9,2": [(2, 1, 4), (1, 1, 9), (5, 4, 2)],
    "Helenius Beal": [(-2, 1, 3), (-2, -1, 3), (1, 1, 4)],
    "Oleg567 3,8,2": [(238, 72, 3), (7, 6, 8), (7347, -1240, 2)],
    "Oleg567 / HHKK I": [(2761, 2761, 2), (0, 239, 3), (0, 3, 13)],
    "Oleg567 / HHKK II": [(0, 2797, 3), (0, 13, 9), (75090, -75090, 2)],
    "unit and 23i": [(78, 78, 2), (0, 23, 3), (0, 1, 1)],
    "unit and 3i": [(0, 1, 1), (11, 11, 2), (0, 3, 5)],
    "unit and 1-i": [(1, 0, 1), (1, -1, 5), (1, 2, 2)],
    "two units": [(0, 1, 5), (0, 1, 5), (1, 1, 2)],
    "2001 archive 2,3,5": [(19, 16, 2), (3, 9, 3), (3, 2, 5)],
}

# Seven comparisons include the sponsor's nonprimitive Singh examples as printed.
SINGH = [
    [(1, -3, 5), (1, -18, 2), (1, 2, 4)],
    [(1, 3, 4), (1, 1, 13), (8, -10, 2)],
    [(3, 2, 3), (3, -2, 3), (4, 6, 2)],
    [(3, 5, 4), (1, -4, 5), (31, -22, 2)],
    [(33, 6, 2), (6, -8, 3), (1, 2, 6)],
    [(1, 2, 6), (3, 1, 7), (25, 50, 2)],
    [(1, 5, 5), (29, 2, 2), (1, -8, 4)],
]

ORDINARY = [
    [(1, 7), (2, 3), (3, 2)], [(2, 5), (7, 2), (3, 4)],
    [(13, 2), (7, 3), (2, 9)], [(2, 7), (17, 3), (71, 2)],
    [(3, 5), (11, 4), (122, 2)], [(33, 8), (1549034, 2), (15613, 3)],
    [(1414, 3), (2213459, 2), (65, 7)], [(9262, 3), (15312283, 2), (113, 7)],
    [(17, 7), (76271, 3), (21063928, 2)], [(43, 8), (96222, 3), (30042907, 2)],
]


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1) ** j * x * determinant([r[:j] + r[j+1:] for r in rows[1:]])
               for j, x in enumerate(rows[0]))


# Halberstadt-Kraus quartic specialized to y^2 = x^3 - 30x + 272.
QUARTIC = {(4, 0, 0): -30, (3, 0, 1): 1904, (2, 2, 0): 3, (2, 0, 2): -2700,
           (1, 1, 2): -1632, (1, 0, 3): 40800, (0, 3, 1): 2, (0, 2, 2): -90,
           (0, 1, 3): 1800, (0, 0, 4): -295936}


def partial(point, indices):
    total = 0
    for degrees, coef in QUARTIC.items():
        powers = list(degrees)
        for index in indices:
            if powers[index] == 0:
                break
            coef *= powers[index]
            powers[index] -= 1
        else:
            total += coef * prod(x ** k for x, k in zip(point, powers))
    return total


def hessian(point):
    return [[partial(point, (i, j)) for j in range(3)] for i in range(3)]


def modular_ratio(point):
    """Unnormalized j-map. Its point-independent constant cancels in quotients."""
    assert partial(point, ()) == 0
    h = hessian(point)
    grad = []
    # det(hessian) has degree 6. The symmetric derivative stencil is exact.
    for i in range(3):
        numerator = 0
        for step, coeff in [(-3, -1), (-2, 9), (-1, -45), (1, 45), (2, -9), (3, 1)]:
            shifted = list(point)
            shifted[i] += step
            numerator += coeff * determinant(hessian(shifted))
        assert numerator % 60 == 0
        grad.append(numerator // 60)
    bordered = [row + [g] for row, g in zip(h, grad)] + [grad + [0]]
    return Fraction(determinant(bordered) ** 3, determinant(h) ** 7)


def main():
    a, b, w = 24216156455, 26823, 1451071247740792
    odd_prime = 181383905967599
    primes = (2, 3, 5, 37, 4517, 8941, 28979, odd_prime)
    assert all(map(is_prime, primes))
    assert (a, b, w) == (5*37*4517*28979, 3*8941, 2**3*odd_prime)
    assert all(p % 4 == 3 for p in (3, 28979, odd_prime))
    for p, x, y in [(5, 1, 2), (37, 1, 6), (4517, 46, 49), (8941, 29, 90)]:
        assert x*x + y*y == p

    triple = [(w, -w, 2), (0, b, 7), (0, a, 3)]
    bases = [(x, y) for x, y, _ in triple]
    left, middle, right = [power((x, y), n) for x, y, n in triple]
    assert (left[0] + middle[0], left[1] + middle[1]) == right
    assert (left, middle, right) == ((0, -2*w*w), (0, -b**7), (0, -a**3))
    assert sum(Fraction(1, n) for _, _, n in triple) == Fraction(41, 42)
    for z, t in combinations(bases, 2):
        assert norm(gaussian_gcd(z, t)) == gcd(norm(z), norm(t)) == 1
    assert 2*w*w == 2**7 * odd_prime**2 and gcd(7, 2) == 1

    target = signature(triple)
    for name, terms in GAUSSIAN.items():
        assert signature(terms) != target, name
    for terms in SINGH:
        assert signature(terms) != target
    for terms in ORDINARY:
        x, y, z = (v**n for v, n in terms)
        assert x + y == z
        assert signature([(v, 0, n) for v, n in terms]) != target

    origin = (0, 1, 0)
    point = (4, -20, 1)
    j0 = 1728 * Fraction(4*(-30)**3, 4*(-30)**3 + 27*272**2)
    assert j0 == -1728 * Fraction(5**3, 3**7)
    j1 = j0 * modular_ratio(point) / modular_ratio(origin)
    assert j1 == 1728 * Fraction(a**3, b**7) and j0 != j1

    print("Gaussian terms:", left, middle, right)
    print("Base norms:", [norm(z) for z in bases], "| Gaussian gcd norms: 1,1,1")
    print("Reciprocal sum: 41/42 | radical of the underlying abc triple:", prod(primes))
    print(f"Compared {len(GAUSSIAN)} Gaussian representatives, {len(SINGH)} Singh entries, "
          f"and {len(ORDINARY)} ordinary representatives. No matching powered norms.")
    print("Normalized modular values j/1728:", j0 / 1728, j1 / 1728)


if __name__ == "__main__":
    main()
