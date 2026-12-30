"""Read paid port books independently, pair each receipt, and test held predictions."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
prior = run_path(str(HERE.parent / "program.py"))
chart = prior["r"]["chart"]
standards = {"W": "W", "T": "T", "LR": "LR", "TT": "TT"}
single = {"B": "CCWMJKK", "U": "CWWMJKK", "D": "CWJJJJK"}
words = ("B", "U", "D", "BB", "BBB", "UD", "UUD", "UDD")
targets = [F(2, 3), F(-1, 3), F(1, 3), F(1), F(0)]


def decode(case, shots, opening, *, commissioning=False):
    sites = case["sites"]
    workers = set(sites.values())
    route = {u: chart(u) for u in workers}
    hand = opening.copy()
    order = {int(u): v for u, v in case["priority"].items()}
    books = {int(u): bytes.fromhex(tape) for u, tape in shots["books"].items()}
    pocket = set(v for edges in route.values() for v in edges) - workers
    assert set(books) == set(order) == workers | pocket
    cursor = dict.fromkeys(books, 0)
    ports = {u: [0, 0, 0] for u in workers}
    repeats = shots["repetitions"]
    assert repeats >= 1 and (not commissioning or repeats == 1)
    recipe = [sites[k] for k in shots["recipe"]]
    for i in range(repeats):
        for payer in recipe:
            while payer in workers:
                door = books[payer][cursor[payer]]
                assert door == hand[payer]
                cursor[payer] += 1
                ports[payer][door] += 1
                hand[payer] = (door + 1) % 3
                payee = route[payer][door]
                receipt = books[payee][cursor[payee]]
                assert 3 <= receipt <= 5 and order[payee][receipt - 3] == payer
                cursor[payee] += 1
                payer = payee
            assert payer in pocket
        if not commissioning:
            assert (hand == opening) == (i + 1 == repeats)
    assert all(cursor[u] == len(book) for u, book in books.items())
    if commissioning:
        return hand
    assert all(a == b == c for a, b, c in ports.values())
    t = {u: F(tally[0], repeats) for u, tally in ports.items()}
    doses = Counter(recipe)
    for u in workers:
        assert 3 * t[u] - sum(t.get(v, 0) for v in route[u]) == doses[u]
    return {k: t[u] for k, u in sites.items()}


def component_differences(raw):
    return [
        raw["U"] - raw["B"],
        raw["D"] - raw["B"],
        raw["UD"] - raw["BB"],
        raw["UUD"] - raw["BBB"],
        raw["UDD"] - raw["BBB"],
    ]


def score(vector, row):
    return sum(a * row[k] for k, a in vector.items())


def subtract(first, second):
    return {k: first[k] - second[k] for k in first}


def measure(case, opening, name, frozen=None):
    sites = case["sites"]
    assert all(sites[k] == prior[k] for k in "CWMJKLRT")
    assert case["setup"]["recipe"] == "CWMJKLRT" + ("A" if "A" in sites else "")
    assert set(sites) == set(case["setup"]["recipe"])
    assert opening == {int(u): v for u, v in case["doors"].items()}
    ready = decode(case, case["setup"], opening, commissioning=True)
    shots = case["shots"]
    assert set(shots) == set(standards) | set(words) | {"plus", "minus"}
    for key, recipe in standards.items():
        assert shots[key]["recipe"] == recipe
    for k, val in single.items():
        assert Counter(sites[j] for j in val) == prior[k]
    for word in words:
        assert shots[word]["recipe"] == "".join(single[k] for k in word)
    read = {key: decode(case, shot, ready) for key, shot in shots.items()}
    x = {"W": 1, "T": -1}
    y = {"L": 1, "R": 1, "T": -2}
    gx = subtract(read["W"], read["T"])
    gy = subtract(read["LR"], read["TT"])
    xx, xy, yy = score(x, gx), score(y, gx), score(y, gy)
    assert score(x, gy) == xy and xx * yy > xy**2 and yy > 0
    alpha = xy / yy
    setting = alpha if frozen is None else frozen
    a, b = setting.numerator, setting.denominator
    assert shots["plus"]["recipe"] == "W" * b
    assert shots["minus"]["recipe"] == "T" * (b - 2 * a) + "L" * a + "R" * a
    gz = subtract(read["plus"], read["minus"])
    assert all(gz[k] == b * gx[k] - a * gy[k] for k in sites)

    def test(source, receiver):
        e = score(x, source)
        assert e > 0
        forward = {w: sum(source[k] for k in shots[w]["recipe"]) for w in words}
        backward = {w: receiver(read[w]) for w in words}
        assert forward == backward
        ratios = [q / e for q in component_differences(backward)]
        return e, score(y, source) / e, ratios

    e, epsilon, ratio = test(gz, lambda t: b * score(x, t) - a * score(y, t))
    _, unbalanced, control = test(gx, lambda t: score(x, t))
    assert unbalanced != 0 and control != targets
    # Re-zero by pooling the four completed reference trials. The tested
    # sources U through UDD themselves ran continuously on each mount.
    corrected = {k: gx[k] - alpha * gy[k] for k in sites}
    _, zero, updated = test(corrected, lambda t: score(x, t) - alpha * score(y, t))
    assert zero == 0 and updated == targets
    assert (epsilon == 0) == (ratio == targets) == (setting == alpha)
    if name != "nine":
        assert (xx, xy, yy) == (F(21, 26), F(3, 4), F(159, 80))
        assert e == F(723, 26) and control[:2] == [F(5, 14), F(-9, 14)]
    else:
        assert alpha == F(4100, 11113) and epsilon == F(-310, 9397)

    def show(rows):
        return ", ".join(map(str, rows))

    print(f"{name}: xGx, yGx=xGy, yGy = {show((xx, xy, yy))}; calibrated y/x = {alpha}")
    print(f"  frozen device e={e}, side residual/e={epsilon}; held = {show(ratio)}")
    print(
        f"  current calibration held = {show(updated)}; uncompensated = {show(control[:2])}"
    )
    return alpha


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    archive = prior["r"]["load"](HERE.parents[1] / "books.json.gz")
    assert set(data) == {"eight", "opposite", "local", "nine"}
    assert data["local"] == {"samePreparation": "eight"}
    frozen = None
    for name, mode in (
        ("eight", "pulse"),
        ("local", "local"),
        ("opposite", "opposite"),
        ("nine", "pulse"),
    ):
        occupied, hand, _ = prior["r"]["past"]["start"](mode, archive[mode]["launch"])
        case = data["eight"] if name == "local" else data[name]
        sites = case["sites"]
        assert set(prior[k] for k in "CWMJKLRT") <= occupied
        if "A" in sites:
            assert sites["A"] == 33360993 and sites["A"] in chart(sites["R"])
        opening = {u: (hand.get(u, 0) if k != "A" else 0) for k, u in sites.items()}
        if name == "local":
            assert opening == {int(u): v for u, v in case["doors"].items()}
            print("Local replacement gives the same eight-worker opening and priority.")
            continue
        setting = measure(case, opening, name, frozen)
        if frozen is None:
            frozen = setting


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
