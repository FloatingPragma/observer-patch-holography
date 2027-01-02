"""Verify the remaining three-copy order with asymmetric flag probabilities."""

from collections import Counter
from gzip import decompress
from itertools import product
from json import loads
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("compressed.py")))
BITS = (0, 1)
ABC = list(product(BITS, repeat=3))
FUNCTIONS = list(product(BITS, repeat=4))

# Units of 1/64000 on nonempty subsets C, B, BC, A, AC, AB, ABC.
H = (8000,) * 7
LAWS = {
    "H": H,
    "0-+": (15559, 9559, 13961, 4359, 6361, 6361, 3319),
    "0++": (2400, 15600, 400, 13200, 8000, 8000, 8000),
    "0--": (7600, 400, 8000, 8000, 8000, 8000, 8000),
    "1-+": (8599, 4279, 9401, 5719, 7001, 6841, 6999),
    "1+-": (10400, 11520, 4000, 10880, 7680, 9760, 5760),
    "1--": (6560, 9760, 8960, 8960, 7680, 5760, 6560),
}


def varies(q, i):
    return q[2 * i] != q[2 * i + 1]


def switch(f, g):
    # One branch varies at A with C fixed to zero, the other vice versa.
    return any(
        varies(f, i)
        and g[2 * i : 2 * i + 2] == (0, 0)
        and varies(g, 1 - i)
        and f[2 - 2 * i : 4 - 2 * i] == (0, 0)
        for i in BITS
    )


def label(sig, b, c, d, e, t, f, g):
    if sig == "++":
        return "0++" if not b and c and e else "H"
    if sig == "-+":
        if b and c and t and not (d and e) and any(varies(f, i) for i in BITS):
            # This combination can be needed in either asymmetric split.
            return "both"
        return "H"
    if sig == "+-":
        return "1+-" if b and e and switch(f, g) else "H"
    raise ValueError(sig)


def demands(sig, b0, c0, d, e, t, f, g):
    p, q = sig[0] == "+", sig[1] == "+"
    m = dict.fromkeys(C["RECORDS"], C["ZERO"])
    for z in m:
        a, b, c = (x - 1 for x in z)
        if min(z):
            m[z] = (f[2 * b + c], b0, c0 if q else g[2 * b + a])
        elif a >= 0 and b >= 0:
            m[z] = (1, b0 if p else a, 0)
        elif a >= 0 and c >= 0:
            m[z] = (1, 0, a ^ t if q else c0)
        elif b >= 0 and c >= 0:
            m[z] = (0, c if p else d, e)
    return m


def checks():
    # First verify every H test, allowing arbitrary nonconstant causal f,g.
    for sig in ("++", "-+", "+-"):
        for b, c, d, e, t in product(BITS, repeat=5):
            if sig != "-+" and (t or d):
                continue
            for f in FUNCTIONS:
                if len(set(f)) == 1:
                    continue
                for g in FUNCTIONS if sig == "+-" else [None]:
                    if g is not None and (
                        len(set(g)) == 1
                        or any(varies(f, i) and varies(g, i) for i in BITS)
                    ):
                        continue
                    args = sig, b, c, d, e, t, f, g
                    if label(*args) == "H":
                        yield "H", demands(*args)

    # Orient b so f varies with c on branch zero. On -- the c flip is free.
    for f in FUNCTIONS:
        if not varies(f, 0):
            continue
        yield "0-+", demands("-+", 1, 1, 0, 1, 1, f, None)
        yield "0++", demands("++", 0, 1, 0, 1, 0, f, None)
        for g in FUNCTIONS:
            if (
                f[0]
                or len(set(g)) == 1
                or any(varies(f, i) and varies(g, i) for i in BITS)
            ):
                continue
            for c, e in product(BITS, repeat=2):
                yield "0--", demands("--", 1, c, 0, e, 0, f, g)

    for i in BITS:
        f = (i, 1 - i, 0, 0)
        for d, e in product(BITS, repeat=2):
            if not d * e:
                yield "1-+", demands("-+", 1, 1, d, e, 1, f, None)
        for j, c in product(BITS, repeat=2):
            g = (0, 0, j, 1 - j)
            yield "1+-", demands("+-", 1, c, 0, 1, 0, f, g)
            for d in BITS:
                yield "1--", demands("--", 1, c, d, 1, 0, f, g)


def weights(name):
    law = LAWS[name]
    return (64000 - sum(law),) + law


def subset(z):
    return 4 * bool(z[0]) + 2 * bool(z[1]) + bool(z[2])


def check(row, m, name):
    den, *entries = row
    assert len(entries) == 152 and den > 0
    assert all(type(x) is int and x >= 0 for x in row)
    residual = [8000 * den] * 64
    for z in reversed(C["RECORDS"]):
        ids = C["ELIGIBLE"][z, m[z]]
        if any(z):
            values = entries[-len(ids) :]
            del entries[-len(ids) :]
            for i, value in zip(ids, values, strict=True):
                residual[i] -= value
                assert residual[i] >= 0
        else:
            values = residual
        assert sum(values) == den * 2 ** z.count(0) * weights(name)[subset(z)]
        for chars in C["WALSH"][z]:
            assert sum(chars[i] * x for i, x in zip(ids, values, strict=True)) == 0
    assert not entries


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    for name in LAWS:
        assert min(weights(name)) >= 0
    for names in (("0-+", "0++", "0--"), ("1-+", "1+-", "1--")):
        for k, s in enumerate(ABC):
            value = 5 * weights("H")[k] + sum(weights(n)[k] for n in names)
            assert value == 39 ** sum(s) * 41 ** (3 - sum(s))
    path = Path(__file__).with_name("unequal_flags.json.gz")
    rows = loads(decompress(path.read_bytes()))
    counts = Counter()
    for row, (name, m) in zip(rows, checks(), strict=True):
        check(row, m, name)
        counts[name] += 1
    print("Verified transports", dict(counts))
    print("Both asymmetric mixtures give the product at 39/80.")


if __name__ == "__main__":
    main()
