"""Compare W's forecast with Z's authenticated acknowledgement and exact local bills."""

from collections import Counter
from fractions import Fraction as F
from itertools import pairwise
from math import isclose, log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
JOBS = HERE.parents[1]
OLD = run_path(str(JOBS / "run.py"))
J = OLD["J"]
SOURCE = J["source"]
SIX = J["SIX"]


def entropy(p):
    return -sum(float(x) * log(x) for x in p if x)


def kl(p, q):
    return sum(float(x) * log(x / y) for x, y in zip(p, q, strict=True) if x)


def paired_law(t):
    return (t / 2, (1 - t) / 2, (1 - t) / 2, t / 2)


def read_specimen(name, row, panel):
    key, mode = name.split()
    roster = panel["roster"]
    assert mode in ("EE", "LL")
    original = panel["cases"][key][mode]
    assert row == {k: original[k] for k in ("frames", "request")}
    local = J["tapes"](row["frames"])
    J["paired"](local, roster)
    bits = tuple(
        OLD["R"]["meter"](local[h], h, u, roster)
        for h, u in zip(panel["writers"], panel["hubs"], strict=True)
    )
    assert bits == (tuple(map(int, key[:2])) if mode == "EE" else (0, 0))
    request = row["request"]
    first_cost = OLD["R"]["pickup"](request["first"], panel, bits)
    received, second_cost = J["report"](panel, request["pooled"], bits, roster)
    assert received[-1] == panel["ack"] and received.count(panel["ack"]) == 1
    cost = first_cost + second_cost
    opening = sum(byte % 8 >= 3 for byte in local[panel["z"]])
    assert opening == 17
    credit = opening + len(received)
    assert credit == 20 + sum(bits) and cost == 29 + 15 * bits[0] + 21 * bits[1]
    bill = Counter(
        (stage_number, h, byte)
        for stage_number, stage in enumerate(
            [*row["frames"], request["first"], request["pooled"]]
        )
        for h, tape in stage.items()
        for byte in bytes.fromhex(tape)
    )
    return bits, credit, cost, bill, Counter(local.items())


def observed(archive, panel, previous, calibration):
    source = archive["windows"]
    roster, w, peer = (archive[k] for k in ("roster", "w", "peer"))
    assert (w, peer) == (previous["w"], previous["peer"])
    specs = {k: read_specimen(k, v, panel) for k, v in archive["specimens"].items()}
    pair_bills = {}
    measured = {}
    for mode in ("ordinary", "early"):
        start = previous["windows"][f"{mode} 73-96"]["end"]
        for period in ("49-72",) if calibration else ("97-120", "121-144"):
            row = source[f"{mode} {period}"]
            if calibration:
                ref = previous["windows"][f"{mode} {period}"]
                assert all(row[k] == ref[k] for k in ("driver", "start", "end"))
            else:
                assert row["start"] == start
            assert len(row["driver"]) == 24
            for f in row["driver"]:
                J["paired"](J["tapes"]([f]), roster)
            seq, end = SOURCE["settings"](row["driver"], w, peer, roster, row["start"])
            start = list(end)
            assert row["end"] == start
            accepted = [
                (i, a, b)
                for i, (a, b) in enumerate(pairwise(seq))
                if a[0] != b[0] and a[1] != b[1]
            ]
            assert len(accepted) == len(row["shots"])
            agreed = sum(a[0] == a[1] for _, a, _ in accepted)
            joint, ticks, raw = Counter(), Counter(), Counter()
            for (i, a, b), (ident, names) in zip(accepted, row["shots"], strict=True):
                assert ident == i
                assert names == [
                    f"{v}/{u} {schedule}"
                    for v, u in ((a, b), (b, a))
                    for schedule in ("EE", "LL")
                ]
                for j, schedule in enumerate(("EE", "LL")):
                    left, right = (specs[names[k]] for k in (j, j + 2))
                    bits0, date0, cost0, bill0, words0 = left
                    bits1, date1, cost1, bill1, words1 = right
                    both = (bill0 + bill1, words0 + words1)
                    assert both == pair_bills.setdefault(schedule, both)
                    if schedule == "LL":
                        assert (date0, date1, cost0 + cost1) == (20, 20, 58)
                    else:
                        assert date0 + date1 == 42 and cost0 + cost1 == 94
                        raw[bits0] += 1
                        joint.update((bits0, bits1))
                        ticks.update((date0, date1))
            size = len(accepted)
            t = F(agreed, size)
            z = F(ticks[20] + ticks[22], ticks.total())
            p = tuple(F(joint[a, b], 2 * size) for a in range(2) for b in range(2))
            assert t == z and p == paired_law(z)
            assert ticks == {
                k: n
                for k, n in ((20, agreed), (21, 2 * (size - agreed)), (22, agreed))
                if n
            }
            measured[mode, period] = (
                p,
                tuple(F(raw[a, b], size) for a in range(2) for b in range(2)),
            )
            print(
                mode,
                period,
                "W / peer",
                f"{agreed}/{size}",
                "Z dates",
                [ticks[k] for k in (20, 21, 22)],
                "EE mean 47 payments, LL mean 29",
            )
    return measured, pair_bills


def main():
    held = J["load"](HERE / "books.json.gz")
    calibration = J["load"](HERE / "calibration.json.gz")
    previous = J["load"](SIX / "books.json.gz")["5"]
    panel = J["load"](JOBS / "jobs.json.gz")["5"]
    train, bills = observed(calibration, panel, previous, True)
    test, held_bills = observed(held, panel, previous, False)
    assert bills == held_bills
    peaks = {mode: train[mode, "49-72"][0] for mode in ("ordinary", "early")}
    assert peaks == {
        k: paired_law(t) for k, t in (("ordinary", F(3, 8)), ("early", F(5, 9)))
    }
    for period, expected in (
        ("97-120", (F(7, 8), F(0))),
        ("121-144", (F(2, 5), F(4, 7))),
    ):
        shifts = {}
        for phase, wanted in zip(("ordinary", "early"), expected, strict=True):
            p, raw = test[phase, period]
            t = p[0] + p[-1]
            assert t == wanted
            for mode, reference in peaks.items():
                q = reference[0] + reference[-1]
                # Compute the predictions and the independent full-record values.
                modular = float(t - q) * log((1 - q) / q)
                full_linear = -sum(
                    float(y - x) * log(x) for x, y in zip(reference, p, strict=True)
                )
                assert isclose(modular, full_linear, abs_tol=1e-14)
                gap = kl((t, 1 - t), (q, 1 - q))
                assert isclose(gap, kl(p, reference), abs_tol=1e-14)
                delta_s = entropy(p) - entropy(reference)
                assert isclose(modular - delta_s, gap, abs_tol=1e-14) and gap > 0
                # When retaining only agreement, an unpaired input can also change
                # the internal split. Directly compare with the *same* calibration.
                lost = kl(raw, reference) - gap
                assert lost > 0
                print(
                    period,
                    phase,
                    mode,
                    "[delta K, delta S, D, unpaired lost D]",
                    *(f"{v:+.9f}" for v in (modular, delta_s, gap, lost)),
                )
                shifts[phase, mode] = modular
        d_ordinary, d_early = (
            shifts["early", r] - shifts["ordinary", r] for r in ("ordinary", "early")
        )
        gap = abs(float(expected[1] - expected[0])) * log(F(25, 12)) / 2
        assert d_ordinary * d_early < 0
        assert isclose(abs(d_ordinary - d_early) / 2, gap, abs_tol=1e-14)
        print(
            period,
            "early minus ordinary at two references",
            d_ordinary,
            d_early,
            "minimax error",
            gap,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
