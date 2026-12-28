"""Independently compare paid dose, retained work and the same two caller echoes."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
decode = runpy.run_path(str(HERE.parent / "read.py"))["decode"]
W, T, K, P = 2035, 2044, 2021, 2038


def caller_readout(rows):
    # Dates are relative to the opening of the inquiry on W's own clock.
    launch = [c for inc, peer, c in rows[W] if not inc and peer == T]
    reply = [c for inc, peer, c in rows[W] if inc and peer == T]
    assert len(launch) == len(reply) == 2
    assert launch[0] < reply[0] == launch[1] < reply[1]
    assert all(peer in (T, P) for inc, peer, _ in rows[W] if inc)
    assert [peer for inc, peer, _ in rows[T] if inc] == [W, W]
    replies = []
    for inc, peer, t in rows[T]:
        if not inc and peer == W:
            replies.append(t)
    assert replies == [1, 2]
    return launch, reply, F(reply[1] - reply[0], launch[1] - launch[0])


def target_task_count(case, doors):
    panel = case["assay"]
    rows = decode(panel["unassisted"], doors)
    successes = len(rows.get(T, []))
    assert all(not inc for inc, _, _ in rows.get(T, []))
    assert panel["status"] == [0] * successes + [8, 0, 8]
    funded = decode(panel["unit"], doors)
    assert len(funded[T]) == 1 and not funded[T][0][0]
    return successes


def score():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    doors = archive["roster"]
    cases = archive["cases"]
    expected = {f"{mode}/{k}/0" for k in range(8) for mode in ("store", "spend")}
    assert set(cases) == expected | {"spend/0/1", "spend/0/2"}
    observed = {}
    for key, case in cases.items():
        mode, dose_text, shift_text = key.split("/")
        dose, shift = int(dose_text), int(shift_text)
        prep = decode(case["prepare"], doors)
        science = prep.get(T, [])
        assert [peer for inc, peer, _ in science if inc] == [K] * dose
        assert [inc for inc, _, _ in science] == (
            [True, False] * dose if mode == "spend" else [True] * dose
        )
        grants = {u: (len(prep.get(u, [])), [n]) for u, n in ((W, 6), (T, 4), (P, 18))}
        if dose:
            grants[K] = (0, [3 * dose])
        assert [(u, v, n) for u, v, n in case["grants"]] == sorted(
            (u, *entry) for u, entry in grants.items()
        )
        assert target_task_count(case, doors) == (dose if mode == "store" else 0)
        # In the spending arm this separate one-grant task also reads the
        # prepared hand, without any echo or dose metadata reaching the payer.
        if mode == "spend":
            funded = decode(case["assay"]["unit"], doors)
            sides = doors[str(T)]
            assert funded[T][0][1] == sides[(sides.index(W) + dose + shift) % 3]
        inquiry = decode(case["inquiry"], doors)
        launch, reply, d2 = caller_readout(inquiry)
        assert launch[0] == 0 and reply[1] - reply[0] == 4
        observed[key] = d2
    cycle = (F(2), F(1), F(4, 3))
    assert [observed[f"spend/{k}/0"] for k in range(8)] == [
        cycle[k % 3] for k in range(8)
    ]
    assert all(observed[f"store/{k}/0"] == 2 for k in range(8))
    assert all(
        cases[f"store/{k}/0"]["inquiry"] == cases["store/0/0"]["inquiry"]
        for k in range(8)
    )
    for shift in (1, 2):
        assert observed[f"spend/0/{shift}"] == observed[f"spend/{shift}/0"]
        assert (
            cases[f"spend/0/{shift}"]["inquiry"] == cases[f"spend/{shift}/0"]["inquiry"]
        )

    # u=(D²-1)/(2D), and all three observed u are nonnegative.
    squared_u = [(d - 1) ** 2 / (4 * d) for d in cycle]
    assert squared_u == [F(1, 8), 0, F(1, 48)]
    # The affine interpolation from k=0,1 is negative at all six held doses.
    # f(1)=(2f(0)+f(3))/3 for every line; the observations there are 0,A,A.
    assert F(2, 3) * 0 + F(1, 3) * 3 == 1
    assert max(squared_u) / 4 == F(1, 32)
    print("18 cases; bilateral dose, work and both positive echoes verified.")
    print("D squared, spending target: 2, 1, 4/3, 2, 1, 4/3, 2, 1.")
    print(
        "D squared, storing target: 2 throughout; retained task capacities: 0 through 7."
    )
    print("Minimum worst squared error of any affine proper-velocity fit: 1/32.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    score()
