#!/usr/bin/env python3
"""Finite diagnostics for joint diagonals and tight frames.

All arithmetic uses integers and fractions. The manuscript supplies
the infinite existence arguments.
"""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product
from math import gcd


def check_fourier(d):
    """Work with twice each lifted input and monomials in a primitive kth root.

    We form the actual sparse fresh commutator, then evaluate the sums of
    exponents on the Fourier diagonal. This checks real-linear operator
    coefficients, including the direction with frequency zero.
    """
    k = 6 * d + 1
    first_spare = k
    active = 4 * d + 1
    count = 0
    for j in range(d):
        for s in range(k):
            # Input Hermitian datum at coordinate j, output position s.
            skew = {}
            h = first_spare + j
            for t in range(3 * d + 1):
                l = j + t
                assert l < active
                coeff = 1 if t == 0 else 2
                skew[h, l] = (coeff, -t * s % k)
                skew[l, h] = (-coeff, t * s % k)
            for (i, l), (c, e) in skew.items():
                assert skew[l, i] == (-c, -e % k)
            for coord in range(d):
                # Matrix of links in coordinate coord after sum/difference.
                a, b = coord, first_spare + coord
                swap = {a: b, b: a}
                terms = []
                for (u, v), (coef, phase) in skew.items():
                    if u in swap and swap[u] < k and v < k:
                        terms.append((v - swap[u], coef, phase))
                    if v in swap and u < k and swap[v] < k:
                        terms.append((swap[v] - u, -coef, phase))
                count += k
                if coord != j:
                    assert not terms
                    continue
                for out in range(k):
                    poly = [0] * k
                    for diff, coef, phase in terms:
                        poly[(phase + diff * out) % k] += coef
                    if s == out:
                        assert poly == [2 * k] + [0] * (k - 1)
                    else:
                        # A multiple of the complete sum over a nontrivial
                        # cyclic subgroup is zero, also for composite k.
                        g = gcd(k, out - s)
                        assert 0 < g < k
                        assert poly == [2 * g if i % g == 0 else 0 for i in range(k)]
    return count


def check_ledger():
    for d in range(1, 65):
        k, r, q, m = 6 * d + 1, 2 * d, d, 5 * d + 1
        assert r + m == k + q and m - 2 * d == 3 * d + 1
        assert r + 2 * m == 2 * k
        assert (d - 1) + 3 * d < k - r
        c = d * k * k
        assert d * (3 * d + 1) * k <= c
        rho = Q(1, 32 * c)
        eps = rho / (8 * c)
        # e^x <= 1/(1-x) for 0<=x<1.
        lipschitz = 2 * (1 / (1 - 2 * rho) - 1)
        assert lipschitz <= 8 * rho and c * lipschitz <= Q(1, 4)
        assert c * (3 * eps + lipschitz * rho) <= rho
        t = Q(1, 2 * k)
        mass = Q(1)
        for _ in range(48):
            assert mass == 2 * k * t == r * t + 2 * m * t
            assert q * t / r == t / 2
            assert mass - k * t == r * (q * t / r) + m * t == mass / 2
            mass -= k * t
            t /= 2
        assert mass == Q(1, pow(2, 48))


def check_tilt():
    # A non-diagonal two-dimensional covariance with unequal weights.
    values = [(Q(-1), Q(0)), (Q(1), Q(1)), (Q(0), Q(2)), (Q(2), Q(-1))]
    prob = [Q(1, 7), Q(1, 7), Q(2, 7), Q(3, 7)]
    mean = [sum(p * v[j] for p, v in zip(prob, values)) for j in range(2)]
    y = [tuple(v[j] - mean[j] for j in range(2)) for v in values]
    c = [
        [sum(p * v[i] * v[j] for p, v in zip(prob, y)) for j in range(2)]
        for i in range(2)
    ]
    a, b, z = c[0][0], c[0][1], c[1][1]
    det = a * z - b * b
    assert b and det > 0 and a > 0
    inv = [[z / det, -b / det], [-b / det, a / det]]
    eta = det / (a + z)
    radius = Q(6)
    assert all(sum(t * t for t in v) <= pow(radius, 2) for v in y)
    scale = eta / (2 * radius)
    for j in range(2):
        all_weights = []
        for sign in (-1, 1):
            factors = [
                1 + sign * scale * sum(x * u for x, u in zip(inv[j], v)) for v in y
            ]
            assert all(Q(1, 2) <= f <= Q(3, 2) for f in factors)
            weights = [f * p for f, p in zip(factors, prob)]
            assert sum(weights) == 1
            for i in range(2):
                assert sum(w * v[i] for w, v in zip(weights, y)) / scale == sign * (
                    i == j
                )
            all_weights.append(weights)
        assert [u + v for u, v in zip(*all_weights)] == [2 * p for p in prob]


def check_overlap():
    """Enumerate four joint masses with given marginals on a rational grid."""
    grid = [Q(n, 8) for n in range(9)]
    by_marginals = {}
    for both, first, second in product(grid, repeat=3):
        neither = 1 - both - first - second
        if neither >= 0:
            pair = both + first, both + second
            by_marginals.setdefault(pair, set()).add(both)
    for a, b in product(grid, repeat=2):
        low, high = max(0, a + b - 1), min(a, b)
        assert by_marginals[a, b] == {x for x in grid if low <= x <= high}

    # Same marginal traces, different ranges of admissible overlaps.
    half = Q(1, 2)
    for a, expected in [((0, 1), (half, half)), ((half, half), (0, half))]:
        bounds = [by_marginals[x, x] for x in a]
        overlap = {(x + y) / 2 for x, y in product(*bounds)}
        assert (min(overlap), max(overlap)) == expected


def tent(t, x):
    return min((1 - t) * x, t * (1 - x))


def edge(diag, theta):
    small = [x for x in diag if 2 * x <= 1]
    big = [x for x in diag if 2 * x > 1]
    index = sum(small, Q(0)) - sum(1 - x for x in big) - sum(theta)
    if index.denominator != 1:
        return False
    if len(big) + index < 0 or len(small) - index - len(theta) < 0:
        return False
    return all(
        sum(tent(t, x) for x in diag) >= sum(tent(t, x) for x in theta)
        for t in set(theta)
    )


def majorized(diag, theta):
    """Independent finite oracle by enumerating possible endpoint counts."""
    for ones in range(len(diag) - len(theta) + 1):
        eigs = sorted(
            [Q(1)] * ones + list(theta) + [Q(0)] * (len(diag) - len(theta) - ones),
            reverse=True,
        )
        if sum(eigs) == sum(diag):
            x = sorted(diag, reverse=True)
            return all(sum(x[:l]) <= sum(eigs[:l]) for l in range(1, len(x) + 1))
    return False


def check_edges():
    grid = [Q(j, 5) for j in range(1, 5)]
    lists = [lst for n in range(6) for lst in combinations_with_replacement(grid, n)]
    yes = no = 0
    for diag, theta in product(lists, repeat=2):
        got = edge(diag, theta)
        assert got == majorized(diag, theta), (diag, theta)
        yes += int(got)
        no += int(not got)
    assert edge([], []) and not edge([], [Q(1, 2)])
    assert not edge([Q(1, 5), Q(4, 5)], [Q(1, 2)] * 2)
    assert edge([Q(1, 2)] * 2, [Q(1, 5), Q(4, 5)])
    # The same fractional spectral value with different multiplicities.
    half = Q(1, 2)
    assert edge([half], [half])
    assert not edge([half], [half, half])
    assert edge([half, half], [half, half])
    assert not edge([half, half], [half])
    # Exact tail lumping inside each linearity interval.
    theta = (Q(2, 5), Q(3, 5))
    for i in range(1, 41):
        x, y = Q(1, pow(2, i + 3)), Q(1, pow(3, i + 2))
        for t in theta:
            assert tent(t, x + y) == tent(t, x) + tent(t, y)
            assert tent(t, 1 - x - y) == tent(t, 1 - x) + tent(t, 1 - y)
    return yes, no


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def transpose(a):
    return [list(v) for v in zip(*a)]


def mm(a, b):
    cols = transpose(b)
    return [[dot(row, col) for col in cols] for row in a]


def identity(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def diff(a, b):
    return [[x - y for x, y in zip(u, v)] for u, v in zip(a, b)]


def hs2(a):
    return sum(dot(row, row) for row in a)


def cut(a, n):
    return [row[:n] for row in a[:n]]


def projections(basis, colors):
    size = len(basis)
    assert mm(basis, transpose(basis)) == identity(size)
    answer = []
    for color in range(3):
        rows = [
            [v if label == color else Q(0) for v, label in zip(row, colors)]
            for row in basis
        ]
        a = mm(rows, transpose(rows))
        assert mm(a, a) == a
        answer.append(a)
    for i in range(size):
        for j in range(size):
            assert sum(a[i][j] for a in answer) == (i == j)
    return answer


def check_cuts(ps):
    n = len(ps[0])
    rows = [[p[i][i] for p in ps] for i in range(n)]
    for length in range(1, n + 1):
        outside = rows[length:]
        leak = sum(map(min, outside))
        xs = [cut(a, length) for a in ps]
        for i, j, l in permutations(range(3)):
            ab = mm(xs[i], xs[j])
            assert hs2(diff(ab, mm(xs[j], xs[i]))) <= 12 * leak
            assert hs2(mm(ab, xs[l])) <= 12 * leak
            assert hs2(ab) <= 2 * sum(min(x[i], x[j]) for x in outside)


def check_blocks():
    a, b = Q(3, 5), Q(4, 5)
    # Two independent edge lifts, then an interior rotation.
    base = [[a, b, 0, 0], [-b, a, 0, 0], [0, 0, a, b], [0, 0, -b, a]]
    rotation = [[b, 0, a, 0], [-a, 0, b, 0], [0, 1, 0, 0], [0, 0, 0, 1]]
    u = mm(rotation, base)
    colors = (0, 1, 1, 2)
    ps = projections(u, colors)
    rows = [[p[i][i] for p in ps] for i in range(4)]
    marks = [[a * a, b * b, 0], [0, a * a, b * b]]
    assert rows[:2] == mm([[b * b, a * a], [a * a, b * b]], marks)
    assert rows[2:] == [[b * b, a * a, 0], [0, b * b, a * a]]
    assert all(min(row) > 0 for row in rows[:2])
    assert edge([rows[2][0]], [1 - marks[0][0]])
    assert edge([rows[3][1]], [1 - marks[1][1]])
    # Read the first three coordinates as a constrained Parseval frame.
    f = [row[:3] for row in u]
    assert mm(transpose(f), f) == identity(3)
    assert [dot(row, row) for row in f] == [1 - p[2] for p in rows]
    for order in permutations(u):
        check_cuts(projections(order, colors))
    # Dense rational orthogonal matrix, no boundary entries.
    v = [1, 2, 3, 4, 5]
    householder = [
        [Q(i == j) - Q(2 * x * y, dot(v, v)) for j, y in enumerate(v)]
        for i, x in enumerate(v)
    ]
    check_cuts(projections(householder, [0, 1, 2, 1, 0]))


def check_obstruction():
    # Uniform first row. Square the positive linear term in Theorem 6.
    tail = Q(3, 10000)
    assert Q(1, 9) - 3 * tail / 2 > 0
    assert pow(Q(1, 9) - 3 * tail / 2, 2) > 4 * tail
    for n in range(1, 41):
        xi = Q(1, 10000 * pow(2, n))
        assert 0 < xi < (1 - xi) / 2 and (1 - xi) / 2 > Q(1, 3)
        assert (
            3 * sum((Q(1, 10000 * pow(2, l)) for l in range(1, n + 1)), Q(0)) + 3 * xi
            == tail
        )
    # Exact three-dimensional rotations approach the leading constant.
    previous = Q(1)
    for n in range(2, 34):
        t = Q(1, pow(2, n))
        y, z = 2 * t / (1 + 2 * t * t), (1 - 2 * t * t) / (1 + 2 * t * t)
        a, c = y * y, z * z
        assert 2 * a + c == 1 and c > a
        m, p = (1 - z) / 2, (1 + z) / 2
        u = [[y, y, z], [m, -p, y], [-p, m, y]]
        assert mm(u, transpose(u)) == identity(3)
        total = sum(min(x * x for x in row) for row in u[1:])
        assert total == 2 * m * m and pow(total, 2) - (1 + c) * total + a * a == 0
        assert 2 * total < 1 + c
        l2 = 2 * pow(1 + y * z, 2) + pow(2 * y * z, 2)
        assert pow(max(Q(0), c * a - Q(3, 2) * total), 2) <= l2 * total
        ratio = total / (a * a)
        assert Q(1, 2) < ratio < previous
        assert ratio == 2 / pow(1 + z, 2)
        previous = ratio
    assert previous - Q(1, 2) < Q(1, pow(2, 60))
    # Paired rotations of an edge basis. Work directly with squared entries.
    for n in range(3, 43):
        param = Q(1, pow(2, n))
        t = 2 * param / (1 + pow(param, 2))
        u = (1 - pow(param, 2)) / (1 + pow(param, 2))
        assert t * t + u * u == 1 and 0 < t < Q(1, 4)
        rows = [
            [u * u / 2, u * u / 2, t * t],
            [pow(u - t * t, 2) / 2, pow(u + t * t, 2) / 2, t * t * u * u],
            [t * t * pow(1 + u, 2) / 2, t * t * pow(1 - u, 2) / 2, pow(u, 4)],
        ]
        assert all(sum(row) == 1 and min(row) > 0 for row in rows)
        assert all(sum(col) == 1 for col in transpose(rows))
        assert min(rows[0][:2]) >= Q(1, 3)
        assert sum(map(min, rows)) <= 4 * t * t


def check_escape():
    assert not edge([Q(1, 2)], [])
    assert edge([Q(1, 2)] * 2, [])
    # A cyclic shift on N+1 columns gives a zero prefix for the rank-one
    # projection, while its first row has escaped the whole prefix.
    for n in range(1, 16):
        unit = identity(n + 1)
        shift = unit[-1:] + unit[:-1]
        assert mm(transpose(shift), shift) == unit
        prefix = cut(shift, n)
        assert dot(prefix[0], prefix[0]) == 0
        assert all(pow(shift[0][i], 2) == 0 for i in range(n))
        assert sum(x * x for x in shift[0]) == 1


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    count = sum(check_fourier(d) for d in range(1, 7))
    print("PASS Fourier commutator and inverse,", count, "coefficient checks")
    check_ledger()
    check_tilt()
    check_overlap()
    print("PASS trace recursion, contraction bounds, covariance tilts, joint masses")
    yes, no = check_edges()
    print("PASS finite edge vs majorization,", yes, "accepted,", no, "rejected")
    check_blocks()
    print("PASS joint edge lifts, frame, finite-section estimates")
    check_obstruction()
    check_escape()
    print("PASS strict obstruction, rational sharpness family, escaping prefixes")
    print("PASS all exact finite diagnostics")


if __name__ == "__main__":
    main()
