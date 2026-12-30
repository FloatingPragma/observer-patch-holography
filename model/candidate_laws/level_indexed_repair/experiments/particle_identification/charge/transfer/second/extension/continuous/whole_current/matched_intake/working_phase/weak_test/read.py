"""Read the control from bilateral words, without trusting a recorded turn label."""

import gzip
from itertools import combinations_with_replacement, permutations
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
prior = run_path(str(HERE.parent / "read.py"))
PATH, SOURCES, observe = (prior[k] for k in ("PATH", "SOURCES", "read_trial"))


def archive(folder):
    return json.loads(gzip.decompress((folder / "books.json.gz").read_bytes()))


def check_cycle(states, doors):
    assert states[0] == states[-1]
    dial = {s: i for i, s in enumerate(states[:-1])}
    assert len(dial) == 144
    gains = []
    for j in range(5):
        diffs = {
            (dial[prior["next_state"](doors, s, j)] - x) % 144 for s, x in dial.items()
        }
        assert len(diffs) == 1
        gains.append(diffs.pop())
    assert gains == [1, 3, 8, 21, 55]
    for n in range(1, 8):
        shifts = {sum(block) % 144 for block in combinations_with_replacement(gains, n)}
        assert ({0, 36, 48, 72} <= shifts) == (n == 7)
    for a in range(144):
        if gcd(a, 144) == 1:
            assert (72 * a) % 144 == 72
    # The same one-payee feedback implements the permutation on both submenus.
    H, T = (2, 3, 0, 1), (0, 2, 3, 1)
    for x in (0, 1):
        assert [states[x + 36 * i][3] for i in range(4)] == [
            32674325,
            32674423,
            32674423,
            32674429,
        ]
    orbit = {tuple(range(4))}
    while True:
        bigger = orbit | {tuple(op[j] for j in g) for op in (H, T) for g in orbit}
        if bigger == orbit:
            break
        orbit = bigger

    def even(g):
        return sum(a > b for j, a in enumerate(g) for b in g[j + 1 :]) % 2 == 0

    assert orbit == {g for g in permutations(range(4)) if even(g)}
    assert tuple(T[H[T[T[j]]]] for j in range(4)) == (3, 2, 1, 0)
    # Which rotations would the two one-payee tests accept on the opening?
    for fixed_points, expected in ((4, (1, 0)), (0, (0, 2)), (1, (2, 4))):
        group = [
            g for g in orbit if sum(i == v for i, v in enumerate(g)) == fixed_points
        ]
        assert (
            sum(g[0] == 0 for g in group),
            sum(g[0] in (1, 2) for g in group),
        ) == expected
    return dial


def check():
    trials = archive(HERE)
    parent = archive(HERE.parent)
    releases = archive(HERE.parents[1])
    assert set(trials) == {"0", "1"}
    for mount, cases in trials.items():
        data = parent[mount]
        doors = {int(k): v for k, v in data["neighbours"].items()}
        priority = {int(k): v for k, v in data["priority"].items()}

        def read(trial, inputs, case, external=True):
            return observe(
                trial,
                doors,
                priority,
                inputs,
                releases[mount][case]["release"],
                external,
            )

        cycle = read(data["calibration"]["cycle"], (0,) * 144, "direct", False)
        dial = check_cycle(cycle, doors)
        assert len(cases) == 72 and len(data["cases"]) == 6
        for name in data["cases"]:
            for load, x in (("parked", 0), ("caught", 1), ("replacement", 1)):
                for mode in ("fixed", "feedback"):
                    for order in ("TTHT", "HTTT"):
                        row = cases[f"{name}/{load}/{mode}/{order}"]
                        # Require the full enrolled opening and initial payment to
                        # match the earlier test. The new trials extend those books.
                        original = data["cases"][name][load]
                        assert (
                            row | {"pulses": row["pulses"][: len(original["pulses"])]}
                            == original
                        )
                        inp = []
                        for feed, _ in row["pulses"]:
                            inp.append(SOURCES.index(feed[0][0]) if feed else -1)
                        assert len(inp) == x + 28
                        assert (
                            inp[:x]
                            == {"parked": [], "caught": [-1], "replacement": [0]}[load]
                        )
                        assert -1 not in inp[x:]
                        states = read(row, inp, name)
                        assert states[0] == cycle[0] and states[x] == cycle[x]
                        y = x
                        for i, letter in enumerate(order):
                            start = x + 7 * i
                            who = states[start][3]
                            step = (
                                72
                                if letter == "H"
                                else 48
                                if mode == "fixed"
                                else {32674325: 0, 32674423: 36, 32674429: 72}[who]
                            )
                            y = (y + step) % 144
                            assert dial[states[start + 7]] == y
                        split = mode == "feedback" and order == "TTHT"
                        assert states[-1][3] == (32674429 if split else 32674423)
                        assert y == x + (108 if split else 72)
    print(
        "144 trials. Fixed order pairs agree. Feedback pairs split on the fourth worker's own last payee."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
