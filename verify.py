"""Exact checks for the 11-isogeny descent. Run with Python 3.8 or later."""
from math import gcd
from fractions import Fraction


def product(u, v, f, m):
    """Ascending coefficients, modulo the monic polynomial f and the integer m."""
    n = len(f) - 1
    assert f[n] == 1 and len(u) <= n and len(v) <= n
    a = [0] * (2*n - 1)
    for i, x in enumerate(u):
        for j, y in enumerate(v):
            a[i+j] += x*y
    for i in range(2*n - 2, n-1, -1):
        for j in range(n):
            a[i-n+j] -= a[i]*f[j]
    return tuple(x % m for x in a[:n])


def power(u, e, f, m):
    v = (1,)
    while e:
        if e % 2:
            v = product(v, u, f, m)
        u = product(u, u, f, m)
        e //= 2
    return v


def projective():
    f = (1,)*7
    pairs = [(j, 1) for j in range(121)] + [(1, 11*j) for j in range(11)]
    for eps, expected in [((1,), [(0, 1), (1, 0)]), ((1, -1), [(120, 1)])]:
        multiplier = power(eps, 13300, f, 121)
        good = []
        for pair in pairs:
            w = product(power(pair, 1330, f, 121), multiplier, f, 121)
            if not any(w[1:]):
                good.append(pair)
        assert good == expected
        print("epsilon", eps, "projective pairs", good)


def character_product():
    S = [a for a in range(1, 39) if gcd(a, 77) == 1]
    assert len(S) == 30

    def b(a):
        return (30*(2*(a % 77)-77) + 33*(2*(2*a % 7)-7)
                + 35*(2*(8*a % 11)-11))

    rows = [[Fraction(b(a*pow(c, -1, 77))) for c in S] for a in S]
    det = 1
    for i in range(30):
        j = next(j for j in range(i, 30) if rows[j][i])
        if j != i:
            rows[j], rows[i] = rows[i], rows[j]
            det = -det
        det *= rows[i][i]
        for j in range(i+1, 30):
            ratio = rows[j][i]/rows[i][i]
            for k in range(i, 30):
                rows[j][k] -= ratio*rows[i][k]
    assert 77*det == 320*4620**30
    print("odd character product", det/4620**30)


def cubic_checks():
    f = (-1, -2, 1, 1)
    one = (1, 0, 0)
    # g = -1/(2+theta) or -343/(2*theta+3)^2.
    for numerator, denominator, expected in [
            (-1, (2, 1), (34, 88, 22)),
            (-343, (9, 12, 4), (1, 99, 99))]:
        inverse = power(denominator, 14629, f, 121)
        assert product(denominator, inverse, f, 121) == one
        g = product((numerator,), inverse, f, 121)
        w = power(g, 1330, f, 121)
        assert w == expected and w != one
        print("torsion test", w)

    s = product((2*pow(7, -1, 11),), (3, 2), f, 11)
    inv_A = product((pow(4, -1, 11),), (2, -1), f, 11)
    v = product(s, power(inv_A, 10, f, 11), f, 11)
    assert v == (3, 5, 3)

    def trace(a):
        terms = [power(a, 11**j, f, 11) for j in range(3)]
        t = tuple(sum(col) % 11 for col in zip(*terms))
        assert t[1:] == (0, 0)
        return t[0]

    assert (trace(v), trace(s)) == (8, 2)
    print("trace tests", trace(v), trace(s))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization so assertions are active.")
    projective()
    character_product()
    cubic_checks()
