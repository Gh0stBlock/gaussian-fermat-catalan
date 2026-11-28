"""Recover the rational j/1728 at a point on the twist attached to y²=x³-30x+272."""
from fractions import Fraction
from itertools import permutations
from math import isqrt, prod


# Terms of the Halberstadt-Kraus quartic, indexed by powers of x, y, z.
A, B = -30, 272
QUARTIC = {
    (4, 0, 0): A, (3, 0, 1): 7*B, (2, 2, 0): 3, (2, 0, 2): -3*A**2,
    (1, 1, 2): -6*B, (1, 0, 3): -5*A*B, (0, 3, 1): 2, (0, 2, 2): 3*A,
    (0, 1, 3): 2*A**2, (0, 0, 4): -4*B**2,
}


def derivative(point, *axes):
    total = 0
    for degrees, coefficient in QUARTIC.items():
        powers = list(degrees)
        for axis in axes:
            if powers[axis] == 0:
                break
            coefficient *= powers[axis]
            powers[axis] -= 1
        else:
            total += coefficient * prod(x**n for x, n in zip(point, powers))
    return total


def determinant(matrix):
    total = 0
    for columns in permutations(range(len(matrix))):
        inversions = sum(a > b for i, a in enumerate(columns) for b in columns[i+1:])
        total += (-1)**inversions * prod(row[j] for row, j in zip(matrix, columns))
    return total


def hessians(point):
    """Return the ordinary Hessian determinant and the bordered Hessian."""
    if derivative(point) != 0:
        raise ValueError("Point is outside the quartic")
    axes = range(3)
    matrix = [[derivative(point, i, j) for j in axes] for i in axes]
    gradient = []
    for k in axes:
        entry = 0
        for i in axes:
            derived_row = [derivative(point, i, j, k) for j in axes]
            entry += determinant(matrix[:i] + [derived_row] + matrix[i+1:])
        gradient.append(entry)
    bordered = [row + [g] for row, g in zip(matrix, gradient)]
    return determinant(matrix), determinant(bordered + [gradient + [0]])


def integer_root(value, exponent):
    """Exact floor of the positive exponent-th root."""
    low, high = 0, 1 << ((value.bit_length() + exponent - 1) // exponent)
    while high - low > 1:
        mid = (high + low) // 2
        if mid**exponent <= value:
            low = mid
        else:
            high = mid
    return high if high**exponent == value else low


def main():
    # The two covariants have fixed normalizations on this quartic. Their
    # constants cancel in the ratio of the j-values (PSS, Lemma 7.7).
    h0, b0 = hessians((0, 1, 0))
    h1, b1 = hessians((4, -20, 1))
    seed_j_over_1728 = Fraction(4*A**3, 4*A**3 + 27*B**2)
    result = seed_j_over_1728 * Fraction(b1, b0)**3 * Fraction(h0, h1)**7
    a, b = integer_root(result.numerator, 3), integer_root(result.denominator, 7)
    w = isqrt((result.numerator - result.denominator) // 2)
    if (a**3, b**7, 2*w*w) != (result.numerator, result.denominator,
                                result.numerator - result.denominator):
        raise ArithmeticError("Power decomposition failed")
    print("j / 1728 =", result)
    print(f"a = {a}, b = {b}, w = {w}")


if __name__ == "__main__":
    main()
