"""Read the two optical arrival books and reconstruct the calibrated contact current."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAIR = run_path(str(HERE.parent / "read.py"))
PARTICLES = next(p for p in HERE.parents if p.name == "particle_identification")
CHARGE = PARTICLES / "charge"
LOAD = PAIR["PARENT"]["load"]
X, D, L, R = 32676889, 32676894, 32676876, 32676866
T, B = 32676884, 32676891


def work_word(stages):
    """Preserve each station and all six successive paid work comparisons."""
    return tuple(
        tuple(
            (u, bytes(b % 8 for b in bytes.fromhex(word)))
            for u, word in sorted(stage.items())
        )
        for stage in stages
    )


def check():
    standards = LOAD(CHARGE / "books.json.gz")
    q, _ = run_path(str(CHARGE / "read.py"))["calibrate"](standards)
    assert [q.get(u, 0) for u in (T, D, B, X, L, R)] == [1, 2, 0, 0, 0, 1]
    flights = LOAD(HERE.parent / "books.json.gz")
    optical = LOAD(HERE.parent.parent / "books.json.gz")
    work = set()
    matched = Counter()
    distinctions = set()
    counts = Counter()
    for key, trial in flights.items():
        sense, source = map(int, key.split("/"))
        chart = trial["chart"]
        for u in (L, D, R, X):
            name = str(u)
            assert (
                chart[name]
                == trial["narrow_chart"][name]
                == standards["rosters"][0][name]
            )
        assert chart[str(X)][0] == [L, D, R]
        assert len(trial["work"]) == 6
        assert trial["work"] == optical[key]["rows"]["0/0"]["work"]
        for stage in trial["work"]:
            PAIR["PARENT"]["scatter"](optical[key]["chart"], stage)
        work.add(work_word(trial["work"]))
        for mode, targets in (("caught", (L, D, R)), ("parked", (L, D)), ("dark", ())):
            burst = trial["modes"][mode]["burst"]
            edges = PAIR["decode"](chart, burst["pages"])
            assert edges == {(X, v): [source] for v in targets}
            assert [v for v, _, _ in burst["retired"]] == list(targets)
            assert all(stock == 2 for _, _, stock in burst["retired"])
            flux = sum(q.get(v, 0) for v in targets) % 3
            assert flux == {"caught": 0, "parked": 2, "dark": 0}[mode]
            counts[mode] += 1
            if mode != "caught":
                continue
            for v, ordinal, _ in burst["retired"]:
                if v in (L, R):
                    assert ordinal == 1
                    receipt = bytes.fromhex(burst["pages"][str(v)])
                    assert receipt == bytes([8 * source + 5])
                    matched[sense, receipt, q.get(v, 0)] += 1
            answers = PAIR["read_answers"](
                chart, trial["modes"][mode]["rows"]["3/5"], mode, source, 3, 5
            )
            distinctions.add(answers)
    assert counts == dict.fromkeys(("caught", "parked", "dark"), 16)
    assert len(work) == 1 and len(distinctions) == 7
    assert all(
        matched[sense, receipt, other] == 1
        for sense, receipt, _ in matched
        for other in (0, 1)
    )
    # For each input (sense, receipt) both residues occur once. A deterministic
    # decoder gets at most the larger count; randomization gives a convex average.
    blind_inputs = {(s, w) for s, w, _ in matched}
    best = sum(max(matched[s, w, r] for r in (0, 1)) for s, w in blind_inputs)
    assert (best, matched.total()) == (16, 32)
    return dict(
        catches=counts["caught"],
        heldOutcomes=len(distinctions),
        bestBlind=best,
        receipts=matched.total(),
    )


if __name__ == "__main__":
    assert __debug__
    print(check())
