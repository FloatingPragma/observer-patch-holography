"""Exact finite witnesses on 8's binary reading, within 2,613 intake gaps."""


def strides(q):
    # v counts the first n-1 independent decisions modulo 40.  The nth
    # must be a grant.  A negative centered correlation excludes a
    # nonnegative self-adjoint transfer on any grid containing this gap.
    v = [1] + [0] * 39
    bad = {}
    power = 1
    for n in range(1, 2614):
        power *= q
        if 40 * q * v[(-29 * n - 1) % 40] < power:
            for h in range(1, 81):
                if n % h == 0:
                    bad.setdefault(h, n)
        v = [(q - 1) * x + v[i - 1] for i, x in enumerate(v)]
    assert set(bad) == set(range(1, 80 if q == 2 else 81))
    assert max(bad.values()) == (1281 if q == 2 else 2613)
    return bad


if __name__ == "__main__":
    for q in (2, 4):
        bad = strides(q)
        print(q, len(bad), max((n, h, n // h) for h, n in bad.items()))
