"""Recover Z's own receipt-clock dates and check each mounted comparison."""

from collections import Counter, defaultdict
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
N, W, P, Z = 33358336, 32670721, 33363969, 33358343
H = 33358338
CREW = (N, W, P, Z)
ORDERS = ("NWPZ", "ZPWN")


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def inspect(trial):
    """Match every event to the endpoint books; date receipts directly from Z's."""
    streams = defaultdict(lambda: [[], []])
    balance = Counter({int(k): v[0] for k, v in trial["before"].items()})
    hands = {int(k): v[1] for k, v in trial["before"].items()}
    science = [(m, tuple(t)) for m, t in trial["science"]]
    pilot = [tuple(t) for t in trial["pilot"]]
    assert len(pilot) in (0, 288) and trial["reserve"] in (0, 1)
    balance[H] += len(pilot) + (trial["reserve"] if pilot else 0)
    for _, donor, dose in trial["funds"]:
        balance[donor] += dose
    for u, v, *_ in pilot:
        assert u == H
        balance[v] -= 1
    for u, v, out, inc, debit, credit in [t for _, t in science] + pilot:
        assert 0 <= out < 3 <= inc < 6
        assert trial["chart"][str(u)][0][out] == v
        assert trial["chart"][str(v)][1][inc - 3] == u
        streams[u][0].append((debit, out, v))
        streams[v][1].append((credit, inc, u))
        balance[u] -= 1
        balance[v] += 1
    assert set(map(int, trial["pages"])) == set(streams)
    date = 0
    observed = []
    for u, pair in streams.items():
        for stream in pair:
            stream.sort()
            assert all(y[0] == x[0] + 1 for x, y in zip(stream, stream[1:]))
        positions = [0, 0]
        for word in bytes.fromhex(trial["pages"][str(u)]):
            incoming = int(word >= 3)
            _, expected, peer = pair[incoming][positions[incoming]]
            positions[incoming] += 1
            assert word == expected
            if not incoming:
                assert word == hands[u]
                hands[u] = (hands[u] + 1) % 3
            if u == Z and incoming:
                if peer == H:
                    date += 1
                else:
                    assert peer == N
                    observed.append(date)
        assert positions == list(map(len, pair))
    assert date == (96 if pilot else 0)
    if pilot:
        assert observed == [m for m, t in science if t[:2] == (N, Z)]
    for k, (stock, hand) in trial["after"].items():
        assert (stock, hand) == (balance[int(k)], hands[int(k)])
    assert all(t[0] in CREW for _, t in science)
    return [(m, t[:4]) for m, t in science], tuple(observed)


def shifted(word, ticks):
    return [(m + ticks, t) for m, t in word]


def analyze():
    first = load(HERE / "books.json.gz")
    held = load(HERE / "held.json.gz")
    controls = {
        (w, k): inspect(v) for w, p in first.items() for k, v in p["trials"].items()
    }
    checks = {(w, k): inspect(v) for w, p in held.items() for k, v in p.items()}
    assert len(controls) == 72 and len(checks) == 56
    original_runs = load(HERE.parent / "books.json.gz")
    for width, label in (("5", "5/1"), ("6", "6/-1")):
        prior = original_runs[label]
        assert first[width]["setup"] == prior["preparation"]
        paid = [
            tuple(t[:4])
            for shot in prior["ordinary"][""]["drive"]
            for t in shot["tickets"]
        ]
        for order in ORDERS:
            assert paid == [t for _, t in controls[width, f"{order}/paced/36/1"][0]]
        for route, arms in prior["routes"].items():
            for arm, shots in arms.items():
                start = held[width][f"NWPZ/{route}-{arm}/36/1"]["before"]
                assert all(start.get(k) == v for k, v in shots[0]["before"].items())
    for w, panel in first.items():
        for order in ORDERS:
            for mode, dose in [
                ("batch", 0),
                ("batch", 1),
                ("batch", 18),
                ("batch", 36),
                ("paced", 18),
                ("paced", 36),
            ]:
                a, b = (panel["trials"][f"{order}/{mode}/{dose}/{on}"] for on in (0, 1))
                assert [[m, t[:4]] for m, t in a["science"]] == [
                    [m, t[:4]] for m, t in b["science"]
                ]
                assert a["after"] == b["after"]
            for mode, period in [("batch", 21), ("paced", 27)]:
                word, dates = controls["5", f"{order}/{mode}/18/1"]
                actual, observed = controls[w, f"{order}/{mode}/36/1"]
                assert actual == word + shifted(word, period)
                assert observed == dates + tuple(t + period for t in dates)
                assert len(word) == 36
                totals = [
                    (sum(t[0] == u for _, t in word), sum(t[1] == u for _, t in word))
                    for u in (N, Z)
                ]
                assert totals == [(9, 9), (21, 3)]
            word = controls["5", f"{order}/batch/18/1"][0]
            original = first["5"]["trials"][f"{order}/batch/18/1"]
            # Additional prepaid stock at Z leaves the first block's legal visits identical.
            assert [m for m, t in word if t[0] == Z] == list(range(1, 22))
            assert all(
                original["before"][str(u)] == original["after"][str(u)] for u in CREW
            )
            assert checks[w, f"{order}/commissioned/54/1"][0] == word + shifted(
                word, 21
            ) + shifted(word, 42)
            assert checks[w, f"{order}/commissioned/36/2"][0] == [
                (2 * m, t) for m, t in word + shifted(word, 21)
            ]
            for at in (W, P, Z):
                word, dates = controls[w, f"{order}/caught-{at}/1/1"]
                assert len(word) == 3 and [t[0] for _, t in word] == [W, N, at]
                assert [t[1] for _, t in word[:2]] == [N, at] and word[-1][1][
                    1
                ] not in CREW
                assert word[-1][0] == 2 and len(dates) == int(at == Z)
                assert controls[w, f"{order}/caught-{at}/0/1"] == ([], ())
    # Learn the intact/withdrawn diagnosis on the narrower collar, pooling both
    # service orders and all three N outlets. The held data are opened afterward.
    labels = defaultdict(set)
    shorter = defaultdict(set)
    for branch in "WPZ":
        for arm in ("intact", "withdrawn"):
            for order in ORDERS:
                dates = checks["5", f"{order}/{branch}-{arm}/36/1"][1]
                labels[dates[:3]].add(arm)
                shorter[dates[:2]].add(arm)
    assert all(len(v) == 1 for v in labels.values())
    assert shorter[7, 16] == shorter[6, 15] == {"intact", "withdrawn"}
    for branch in "WPZ":
        for arm in ("intact", "withdrawn"):
            for order in ORDERS:
                dates = checks["6", f"{order}/{branch}-{arm}/36/1"][1]
                assert labels[dates[:3]] == {arm}
    # Suppressing the appointment makes even four successive intervals ambiguous.
    for w in first:
        for order in ORDERS:
            a = checks[w, f"{order}/P-intact/36/1"][1][:5]
            b = checks[w, f"{order}/W-withdrawn/36/1"][1][:5]
            assert tuple(v - u for u, v in zip(a, b)) == (3,) * 5
    return controls, checks


if __name__ == "__main__":
    controls, checks = analyze()
    for mode in ("batch", "paced"):
        print(mode, "Z receipts", controls["5", f"NWPZ/{mode}/36/1"][1])
    print(
        "W intact / withdrawn",
        *(checks["6", f"NWPZ/W-{a}/36/1"][1][:3] for a in ("intact", "withdrawn")),
    )
    print(
        "128 native trials; 12 held classifications; 21-, 27- and 42-tick periods checked."
    )
