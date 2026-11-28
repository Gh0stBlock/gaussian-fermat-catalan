"""Check the (2, 7, 3) identity and primitivity using exact Gaussian arithmetic."""
from fractions import Fraction
from itertools import combinations


def multiply(z, t):
    x, y = z
    u, v = t
    return x*u - y*v, x*v + y*u


def power(z, exponent):
    result = (1, 0)
    for _ in range(exponent):
        result = multiply(result, z)
    return result


def norm(z):
    return z[0]**2 + z[1]**2


def gaussian_gcd(z, t):
    """Euclidean gcd, determined up to multiplication by a unit."""
    while t != (0, 0):
        denominator = norm(t)
        numerator = multiply(z, (t[0], -t[1]))
        # Round both components to the nearest integer, ties upward.
        quotient = tuple((2*n + denominator) // (2*denominator) for n in numerator)
        product = multiply(t, quotient)
        remainder = (z[0] - product[0], z[1] - product[1])
        if norm(remainder) >= denominator:
            raise ArithmeticError("Euclidean norm did not decrease")
        z, t = t, remainder
    return z


def main():
    a, b, w = 24_216_156_455, 26_823, 1_451_071_247_740_792
    x, y, z = (w, -w), (0, b), (0, a)
    square, seventh, cube = power(x, 2), power(y, 7), power(z, 3)
    lhs = (square[0] + seventh[0], square[1] + seventh[1])
    if lhs != cube or cube != (0, -(a**3)) or 2*w*w + b**7 != a**3:
        raise ArithmeticError("The proposed identity fails")
    if min(map(norm, (x, y, z))) <= 1:
        raise ArithmeticError("A base has norm at most one")
    gcds = [gaussian_gcd(left, right) for left, right in combinations((x, y, z), 2)]
    if any(norm(g) != 1 for g in gcds):
        raise ArithmeticError("A pair of bases shares a nonunit factor")
    signature = sum(Fraction(1, e) for e in (2, 7, 3))
    if signature != Fraction(41, 42) or signature >= 1:
        raise ArithmeticError("Invalid signature")
    print("X^2 + Y^7 = Z^3 =", cube)
    print("Gaussian gcds (XY, XZ, YZ):", gcds)
    print("Reciprocal exponent sum:", signature)


if __name__ == "__main__":
    main()
