"""An exact frequency test on functions of the finite frame, without floating point."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GROUP = run_path(str(HERE / "cover.py"))
LAB = GROUP["LAB"]
mul = GROUP["mul"]
ONE, Z = GROUP["ONE"], GROUP["MINUS"]
A, B = (GROUP["LIFTS"][k] for k in "AB")


def inverse(g):
    a, b, c, d = g
    return d, -b % 5, -c % 5, a


def classify(frames):
    ports = {mul(mul(inverse(g), A), g) for g in frames}
    squares = {mul(g, g) for g in ports}
    assert len(ports) == len(squares) == 12 and ports.isdisjoint(squares)
    assert B in squares and {inverse(g) for g in ports} == ports
    assert {mul(g, mul(mul(g, g), mul(g, g))) for g in ports} == {ONE}
    generated = {ONE}
    while (new := {mul(g, p) for g in generated for p in ports} - generated):
        generated.update(new)
    assert generated == frames
    return ports, squares


def missing(frames, ports, squares):
    # 5 D, where D sums both second-frequency projectors over all ports.
    # A coefficient (a,b) denotes a + b phi, phi^2 = phi + 1.
    edges = [(ONE, 24, 0)]
    edges.extend((g, 0, -2) for g in ports)
    edges.extend((g, -2, 2) for g in squares)
    table = {g: [(mul(g, h), a, b) for h, a, b in edges] for g in frames}

    def factor(f, root):
        # Right multiplication by (root I - 5 D).
        out = {g: (root*a, root*b) for g, (a, b) in f.items()}
        for g, (a, b) in f.items():
            for h, c, d in table[g]:
                x, y = out[h]
                out[h] = (x-a*c-b*d, y-a*d-b*c-b*d)
        return out

    f = {g: (int(g == ONE), 0) for g in frames}
    scale = 1
    for root in (20, 24, 30, 40, 60):
        f = factor(f, root)
        scale *= root
    assert set(factor(f, 0).values()) == {(0, 0)}
    # f / scale is now the exact orthogonal projection. It is the identity
    # at zero and the preceding equality kills its product with D.
    return f, scale


def smoothness(frames, ports, f, scale):
    # For T = sum of port shifts, multiply by T - (r + s phi) I.
    def shift(v, r, s):
        out = {}
        for g, (a, b) in v.items():
            terms = [v[mul(g, p)] for p in ports]
            out[g] = (sum(x for x, _ in terms)-r*a-s*b,
                      sum(y for _, y in terms)-r*b-s*(a+b))
        return out

    def zero(v):
        assert set(v.values()) == {(0, 0)}

    even, odd, rest = {}, {}, {}
    assert scale % 120 == 0
    for g, (a, b) in f.items():
        c, d = f[mul(g, Z)]
        even[g] = (a+c-2*(scale//120), b+d)
        odd[g] = (a-c, b-d)
        rest[g] = (scale*int(g == ONE)-a, -b)
    zero(shift(even, 0, 4))
    zero(shift(odd, -6, 6))
    for root in ((0, 0), (2, 0), (-3, 0), (4, -4), (0, -6)):
        rest = shift(rest, *root)
    zero(rest)


def recover(data, panel):
    """Infer the word before consulting the registered tour or counting frames."""
    rim = LAB["PANELS"][panel]
    books = {str(data["rim"][i]): data["cases"]["tour"]["books"][str(data["rim"][i])]
             for i in rim}
    answers = LAB["detect"](data, books, panel)
    between = []
    for j in rim:
        u = str(data["rim"][j])
        priority = data["roster"][u][1]
        pilot = data["pilots"][(0, 1, 2, 5).index(j)]
        cuts = bytes.fromhex(books[u]).split(bytes([3 + priority.index(pilot)]))
        between.append([len(w) for w in cuts[7:-1:7]])
    # Only the step from 0 to 1 is ambiguous in the survey pair alone.
    exits = ({"A": (1, 2), "B": (2, 1)}, {"A": (4, 0), "B": (0, 4)})[panel]
    word = []
    for x, y, p, q in zip(answers[:-1], answers[1:], *between, strict=True):
        letter, = [c for c, row in LAB["AFTER"].items()
                   if row[x] == y and (x != 0 or exits[c] == (p, q))]
        word.append(letter)
    return "".join(word), answers


def enrol(data):
    word, answers = recover(data, 0)
    assert recover(data, 1) == (word, answers)
    assert word == (LAB["TOUR"] + "A") * 5 and answers[0] == 0
    frames = {}
    here = ONE
    for letter, x in zip(word, answers[1:], strict=True):
        here = mul(here, A if letter == "A" else mul(Z, B))
        assert frames.setdefault(here, x) == x
    assert len(frames) == 120 and all(frames[mul(g, Z)] == x for g, x in frames.items())
    return frames


def check(frames):
    ports, squares = classify(set(frames))
    f, scale = missing(frames, ports, squares)
    smoothness(frames, ports, f, scale)
    # Conjugation-invariance lets either regular action compute these traces.
    assert all(f[mul(h, x)] == f[mul(x, h)] for h in frames for x in (A, B))

    def trace(g):
        a, b = f[inverse(g)]
        assert (120*a) % scale == (120*b) % scale == 0
        return 120*a // scale, 120*b // scale

    assert [trace(g) for g in (ONE, Z, A, mul(Z, A))] == [
        (14, 0), (6, 0), (-1, 5), (3, 1)
    ]
    # On a function of the last survey alone the kernel averages all five.
    for g in frames:
        totals = Counter()
        for h, (a, b) in f.items():
            totals[frames[mul(g, h)], 0] += 5*a
            totals[frames[mul(g, h)], 1] += 5*b
        assert totals == Counter({(j, 0): scale for j in range(5)})

    def character(g):
        # The signed pieces of the kernel are one constant plus three
        # triplets and two doublets. Return one triplet plus one doublet.
        a, b = trace(g)
        c, d = trace(mul(Z, g))
        x, y = 5*a-c-4, 5*b-d
        assert x % 12 == y % 12 == 0
        return x // 12, y // 12

    # 2 cos(2 pi k/5), again as pairs of integers.
    cosine = ((2, 0), (-1, 1), (0, -1), (0, -1), (-1, 1))
    powers = {p: [ONE, p, mul(p, p), inverse(mul(p, p)), inverse(p)] for p in ports}
    for p, xs in powers.items():
        for q, ys in powers.items():
            a = b = 0
            for i, x in enumerate(xs):
                for j, y in enumerate(ys):
                    u, v = character(mul(x, y))
                    c, d = cosine[(i+j) % 5]
                    a += u*c + v*d
                    b += u*d + v*c + v*d
            # Twice 25 times the trace of the product of the two answers.
            assert b == 0 and a == (100 if p == q else 0 if mul(p, q) == ONE else 40)


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    frames = enrol(data["0"])
    assert frames == enrol(data["4"]) == enrol(data["5"])
    check(frames)
    print("Both panels recover 120 formal frames. First harmonic gives 3 + 2.")
    print("Last survey only: constants. All 144 pulse overlaps checked.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
