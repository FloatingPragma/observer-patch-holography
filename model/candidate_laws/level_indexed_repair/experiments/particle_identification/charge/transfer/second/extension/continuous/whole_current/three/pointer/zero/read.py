"""Test the reference subtraction and the side payments independently."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
q = run_path(str(HERE / "program.py"))
r = q["r"]
p = r["past"]
m = p["meter"]
C, W, M, J, K = r["PATH"]
two = run_path(str(HERE.parent / "two.py"))


def check(data, mode, baseline, meters):
    assert data.keys() == q["programs"].keys()
    reverse = mode == "opposite"
    cut = p["start"](mode, baseline["launch"])
    initial = m["directions"](data["blank"][1])
    reference = [get(data["blank"][1], {})[0] for get in meters]
    answers = {}
    for key, funds in q["programs"].items():
        old, fresh, probe = data[key]
        if key in baseline["rows"]:
            assert [old, probe] == baseline["rows"][key][::2]
        after, sent, loss = p["replay"](cut, funds, old, reverse)
        p["replay"](after, dict.fromkeys(q["panel"], 2), fresh, reverse, 2)
        p["replay"](after, {p["X"]: 1}, probe, reverse)
        income = {u: old.get(str(u), "") for u in m["listeners"]}
        sign, full = m["read"](initial, m["directions"](fresh), income, reverse)
        assert (
            full == sum(n * r["Q"].get(u, 0) for u, n in funds.items())
            and sign == full % 3
        )
        corrected = []
        for period, get, start in zip((55, 144), meters, reference, strict=True):
            position, addition = get(fresh, old)
            corrected.append((position - start - addition) % period)
        price = two["join"](*corrected)
        assert price == q["price"](funds)
        answers[key] = (price, full, after, sent, loss)
    assert {answers["at-" + u][1] for u in ("L", "R")} == {-1, 1}
    for name, weight in [("B", 144), ("BB", 288), ("BBB", 432)]:
        assert answers[name][:2] == (weight, 0)
    assert {
        k: answers[k][0] - answers["B" * len(k[:-1])][0]
        for k in ("u0", "d0", "ud0", "uud0", "udd0")
    } == {"u0": 2, "d0": -1, "ud0": 1, "uud0": 3, "udd0": 0}
    for pair, turns in {
        "U": {},
        "D": {J: 3},
        "UD": {J: 3, C: -3},
        "UUD": {J: 3, C: -3},
        "UDD": {J: 6, C: -3},
    }.items():
        a, b = (pair + "/" + side for side in ("left", "right"))
        x, u, first, counts, loss = answers[a]
        y, v, second, other, lost = answers[b]
        assert u == v == 0 and x == y and first[:2] == second[:2] and loss == lost
        assert {
            t: counts[t] - other[t]
            for t in counts.keys() | other.keys()
            if counts[t] != other[t]
        } == turns
        assert (data[a][0] == data[b][0]) == (pair == "U")
        assert first == second and first[2] == 1 and not loss
        assert data[a][1:] == data[b][1:]
    for wrong, source, probe_same in (
        ("miss", 0, True),
        ("replace", 1, True),
        ("return", 0, False),
    ):
        assert answers[wrong][:2] == (432, source)
        assert answers[wrong][2][:2] != answers["UDD/right"][2][:2]
        assert data[wrong][1] != data["UDD/right"][1]
        assert (data[wrong][2] == data["UDD/right"][2]) == probe_same
    print(
        mode,
        len(data),
        "programs. All five balances close. All three side controls separated.",
    )


def main():
    meters = two["calibrate"]()
    data = r["load"](HERE / "books.json.gz")
    shots = r["load"](HERE.parent / "parts.json.gz")
    assert shots.keys() == data.keys() and len(data) == 4
    for mode, rows in data.items():
        check(rows, mode, shots[mode], meters)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
