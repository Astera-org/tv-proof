"""Enclose the 54-spike example and its pressures by the same residue sum."""

from math import prod

from flint import arb, arb_mat, arb_series, ctx

CENTER = (64212736065096, 99999867196671, 574931023870328)
UNIT = 10**16
SIGNS = [-1] * 9 + [1] * 5 + [-1] * 6 + [1] * 8


def isolate():
    ctx.prec, ctx.cap = 608, 3
    center = [arb(x) / UNIT for x in CENTER]
    certify(center, UNIT)
    for _ in range(4):
        value, jacobian = system(center)
        step = jacobian.inv() * value
        center = [(x - step[i, 0]).mid() for i, x in enumerate(center)]
    cube = certify(center, 10**150)
    if not all(abs(y * UNIT - x) < 1 for x, y in zip(CENTER, cube)):
        raise ArithmeticError("Different boxes")
    a, h, d = [110 * x.atan() / arb.pi() for x in cube]
    if not (0 < a < d and 0 < h < 55 - 27 * d):
        raise ArithmeticError("Invalid gaps")
    if not (
        22483194567 < 10**11 * a < 22483194568
        and 201085486808 < 10**11 * d < 201085486809
    ):
        raise ArithmeticError("Split constants")
    return a, h, d


def certify(center, scale):
    cube = [x + arb(0, 1) / scale for x in center]
    value, jacobian = system(center)
    _, bounds = system(cube)
    inverse = jacobian.inv()
    step = norm(inverse * value)
    identity = arb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    ratio = norm(identity - inverse * bounds)
    slope = bounds[0, 2] * (1 + cube[2] ** 2) / 4
    if not (2 * scale * step < 1 and 100 * ratio < 1 and -2 < slope < -1):
        raise ArithmeticError("Root or slope bound failed")
    return cube


def norm(matrix):
    return max(sum(abs(x) for x in row).upper() for row in matrix.tolist())


def system(t):
    directions = ("100", "010", "001", "110", "101", "011")
    a, b, c, ab, ac, bc = [balance(t, v) for v in directions]
    x, y, z = ab[2] - a[2] - b[2], ac[2] - a[2] - c[2], bc[2] - b[2] - c[2]
    return arb_mat([[a[0]], [a[1]], [b[1]]]), arb_mat(
        [[a[1], b[1], c[1]], [2 * a[2], x, y], [x, 2 * b[2], z]]
    )


def balance(t, direction):
    a, h, d = [2 * arb_series([x, int(v)]).atan() for x, v in zip(t, direction)]
    angles = [0] + [
        a + (j - 1) * d + (9 <= j <= 19) * h + (j >= 20) * (arb.pi() - 27 * d)
        for j in range(1, 28)
    ]
    return signed_sum(angles)


def pressures(angles):
    # Move every site after gap i one radian. The last gap compensates.
    slopes = [
        signed_sum([arb_series([a, int(j > i)]) for j, a in enumerate(angles)])[1] / 4
        for i in range(28)
    ]
    return [slopes[8] - v for v in slopes]


def signed_sum(angles):
    return sum(sign * residue(j, angles) for j, sign in enumerate(SIGNS))


def residue(j, angles):
    gaps = [
        angles[j] - x
        for k, x in enumerate(angles)
        if k != j
        for _ in range(1 + (k > 0))
    ]
    weight = -sum(x.cos() / x.sin() for x in gaps) / 2 if j else 1
    return weight / prod(2 * x.sin() for x in gaps)
