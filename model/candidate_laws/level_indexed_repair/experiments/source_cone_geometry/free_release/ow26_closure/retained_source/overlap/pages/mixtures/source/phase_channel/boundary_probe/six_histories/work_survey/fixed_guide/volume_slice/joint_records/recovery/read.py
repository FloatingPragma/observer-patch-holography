"""Sharp recovery errors for the actual early and late cohorts, in total variation."""

from collections import Counter
from fractions import Fraction as F
from math import log, prod
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
J = run_path(str(HERE.parent / "read.py"))
KEYS = J["KEYS"]


def marginal(distribution, partition):
    return tuple(
        sum(p for p, group in zip(distribution, partition, strict=True) if group == i)
        for i in range(1 + max(partition))
    )


def apply(distribution, channel):
    assert len(distribution) == len(channel)
    assert all(len(row) == 4 and min(row) >= 0 and sum(row) == 1 for row in channel)
    return tuple(
        sum(p * row[k] for p, row in zip(distribution, channel, strict=True))
        for k in range(4)
    )


def tv(p, q):
    return sum(abs(a - b) for a, b in zip(p, q, strict=True)) / 2


def test_gap(p, q, slope):
    return sum(max(0, a - slope * b) for a, b in zip(p, q, strict=True))


def relative_entropy(p, q):
    return sum(a * log(a / b) for a, b in zip(p, q, strict=True) if a)


def experiment():
    src, _, panels, ordinary = J["source"]["source_books"]()
    counts = J["natural"]("5", (src, panels, ordinary))
    p = counts["early 49-72"]
    q = counts["ordinary 49-72"]
    assert p == (2, 3, 1, 3) and q == (1, 2, 3, 2)
    data = J["load"](HERE.parent / "books.json.gz")["5"]
    books = []
    z_results = []
    for key in KEYS:
        shot = data["cases"][key]["between"]
        book = J["tapes"]([*shot["layers"], *shot["through"], shot["report"]])
        J["paired"](book, data["roster"])
        bits = tuple(int(v) for v in key.split("/")[0])
        assert shot["z_start"] == 17
        returned, _ = J["report"](
            data, shot["requests"]["normal"], bits, data["roster"]
        )
        assert len(returned) == 3 + sum(bits)
        books.append(book)
        z_results.append(returned)
    assert len(set(z_results)) == 4
    observed = Counter()
    for h in set().union(*books):
        tapes = [book.get(h, b"") for book in books]
        # Assign consecutive output symbols independent of the numerical addresses.
        classes = {t: i for i, t in enumerate(dict.fromkeys(tapes))}
        observed[tuple(classes[t] for t in tapes)] += 1
    assert observed == {(0, 0, 0, 0): 120, (0, 0, 1, 1): 5, (0, 1, 0, 1): 5}
    return tuple(F(v, sum(p)) for v in p), tuple(F(v, sum(q)) for v in q)


def main():
    p, q = experiment()
    midpoint = tuple((a + b) / 2 for a, b in zip(p, q, strict=True))
    rows = {
        "left": (
            (0, 0, 1, 1),
            F(32, 45),
            F(1, 11),
            ((0, F(1, 2), 0, F(1, 2)), (F(19, 55), F(1, 10), F(5, 11), F(1, 10))),
        ),
        "right": (
            (0, 1, 0, 1),
            F(2, 3),
            F(1, 12),
            ((0, F(5, 24), F(7, 12), F(5, 24)), (F(1, 3), F(1, 3), 0, F(1, 3))),
        ),
        "constant": ((0, 0, 0, 0), F(1), F(19, 144), (midpoint,)),
        "both": (
            (0, 1, 2, 3),
            F(1),
            F(0),
            tuple(tuple(int(i == j) for i in range(4)) for j in range(4)),
        ),
    }
    for name, (part, lam, target, channel) in rows.items():
        px, qx = marginal(p, part), marginal(q, part)
        lower = (test_gap(p, q, lam) - test_gap(px, qx, lam)) / (1 + lam)
        errors = tv(p, apply(px, channel)), tv(q, apply(qx, channel))
        assert lower == target == max(errors)
        appended = tuple(q[k] * px[part[k]] / qx[part[k]] for k in range(4))
        loss = relative_entropy(p, q) - relative_entropy(px, qx)
        assert abs(relative_entropy(p, appended) - loss) < 1e-14
        assert (
            tv(p, appended)
            == {
                "left": F(26, 135),
                "right": F(5, 36),
                "constant": F(19, 72),
                "both": F(0),
            }[name]
        )
        print(
            f"{name}: TV errors {errors[0]}, {errors[1]}; sharp lower bound {lower} at λ={lam}; reference append loses {loss:.9f} nats."
        )
    ql, qr = marginal(q, rows["left"][0]), marginal(q, rows["right"][0])
    interaction = tuple(q[i] / (ql[i // 2] * qr[i % 2]) for i in range(4))
    assert interaction == (F(2, 3), F(4, 3), F(6, 5), F(4, 5))
    powers = [72 * (b - a) for a, b in zip(p, q, strict=True)]
    assert all(v.denominator == 1 for v in powers)
    ratio = prod(r ** int(k) for r, k in zip(interaction, powers, strict=True))
    assert ratio == F(3**32, 2**12 * 5**13) > 1
    print(
        f"Signed change of the reference modular interaction = ln(3^32/(2^12 5^13))/72 = {log(ratio) / 72:+.12f} nats."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
