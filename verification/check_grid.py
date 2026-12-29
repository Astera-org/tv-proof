"""A rational-grid failure above 1/m, using only integers and fractions."""

from fractions import Fraction
from functools import lru_cache
from math import ceil, factorial, floor, prod

M, H, N = 219, 5995, 47960
D = 10**16
PI = Fraction(31415926535897932, D)


def main():
    sites, originals = geometry()
    check_fourier_indices()
    check_pi()
    a, b = [0, 0], [0, 0]
    for i, y in enumerate(sites):
        lo, hi = weight_bounds(y, sites)
        require(0 < lo <= hi < 64 * D)
        if y in originals:
            require((-1) ** i == originals[y])
        total = a if y in originals else b
        total[0] += lo
        total[1] += hi
    check_totals(a, b)


def geometry():
    require(N == 8 * H == M**2 - 1)
    original = {}
    moved = {0}
    for j in range(27):
        x = M * j + 41 * (1 + (j >= 8) + (j >= 19))
        sign = 1 if 8 <= j < 13 or j >= 19 else -1
        original[x] = sign
        moved.add(x - sign)
    sites = sorted(set(original) | moved)
    require(len(sites) == 55 and sites[0] == 0 and sites[-1] < H)
    sequence = sorted(original)
    gaps = [y - x for x, y in zip(sequence, sequence[1:] + [sequence[0] + H])]
    require(sorted(gaps) == [219] * 25 + [260] * 2)
    require(Fraction(M, N) > Fraction(1, M))
    require(Fraction((M + 1) * M, N) == Fraction(219, 218))
    return sites, original


def check_fourier_indices():
    # Lagrange interpolation at 55 points kills degrees 0 through 53.
    modes = [k for k in range(-M, M + 1) if k % 8 == 4]
    powers = [Fraction(53, 2) - Fraction(k, 8) for k in modes]
    require(powers == list(range(53, -1, -1)))


def check_pi():
    def partial(q, n):
        return sum(
            Fraction((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(n)
        )

    lo = 16 * partial(5, 14) - 4 * partial(239, 5)
    hi = 16 * partial(5, 15) - 4 * partial(239, 6)
    require(PI < lo < hi < PI + Fraction(1, D))


def weight_bounds(y, sites):
    factors = [sine_factor(abs(y - z)) for z in sites if z != y]
    denominator_lo = prod(a for a, b in factors)
    denominator_hi = prod(b for a, b in factors)
    numerator = D**55
    return numerator // denominator_hi, -(-numerator // denominator_lo)


@lru_cache(None)
def sine_factor(distance):
    """Enclose D times twice the absolute sine by two integers."""
    t = Fraction(min(distance, H - distance), H)
    x, y = PI * t, (PI + Fraction(1, D)) * t
    require(0 < x < y < PI / 2)
    lo = floor(2 * D * sine_sum(x, 12))
    hi = ceil(2 * D * sine_sum(y, 13))
    require(0 < lo <= hi)
    return lo, hi


def sine_sum(x, count):
    return sum(
        (-1) ** j * x ** (2 * j + 1) / factorial(2 * j + 1) for j in range(count)
    )


def check_totals(a, b):
    require(871267096 * D < a[0] * 10**7 <= a[1] * 10**7 < 871267097 * D)
    require(871266691 * D < b[0] * 10**7 <= b[1] * 10**7 < 871266692 * D)
    require(25000 * (a[0] - b[1]) > D)
    print("Scale", D, "original sum", a, "other sum", b)
    print("Verified m=219, 216 unit signs, m times spacing 47961/47960")
    print("Strict TV saving greater than 1/200000")


def require(condition):
    if not condition:
        raise ArithmeticError("Grid example failed")


if __name__ == "__main__":
    main()
