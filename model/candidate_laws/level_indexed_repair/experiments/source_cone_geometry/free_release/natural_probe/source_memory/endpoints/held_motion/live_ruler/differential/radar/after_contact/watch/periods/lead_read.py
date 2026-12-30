"""Bound the free-event interval using only one receiver's signed order."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "read.py"))
W, graph, load, follow = (B[k] for k in ("W", "graph", "load", "chain_after"))


def read():
    records = load(HERE / "lead.json.gz")
    assert not records["caught"]
    arms = load(HERE.parents[1] / "books.json.gz")["cases"]
    source = load(W["SOURCE"] / "late.json.gz")["2"]
    chart = {int(h): v for h, v in source["chart"].items()}

    def trace(arm):
        return W["MAIN"]["R"]["flight"](
            arms[arm]["flights"]["258"], 258, chart, source["sink"]
        )[0]

    path = trace("direct")
    assert len(trace("caught")) == 9
    ratio = None
    for cut, a, b, r, k in (
        (257, 259, 271, 135, 128),
        (364, 366, 378, 116, 119),
        (1257, 1258, 1270, 608, 553),
    ):
        c = records["direct"][str(cut)]
        paid = c["start"][str(r)][1]
        science = path[cut:b]
        assert k not in [h for h, _, _ in science] + [r]
        bare, t0 = graph(c["bare"])
        joint, t = graph(c["combined"])
        control, pilot = graph(c["pilot"])
        assert all(not x & 8 for s in pilot.values() for x in s)
        assert all(not x & 16 for s in t0.values() for x in s)
        route = follow(joint, t, chart, science)
        old = follow(bare, t0, chart, science)
        events = [route[i - cut - 1][1] for i in [a, b]]
        old_events = [old[i - cut - 1][1] for i in [a, b]]
        assert all(route[i - cut - 1][0] == old[i - cut - 1][0] == r for i in (a, b))
        inlet = 3 + chart[r][1].index(k)
        marks = [i for i, w in enumerate(t[r], 1) if w % 8 == inlet and w & 16]
        pm = [i for i, w in enumerate(pilot[r], 1) if w % 8 == inlet and w & 16]
        limits = []
        sweeps = []
        for i in events:
            num = sum(j < i for j in marks)
            assert num > 0 and num < len(marks) and marks[num - 1] < i < marks[num]
            limits.append((num, num + 1))
            (mark,) = [
                j
                for j in marks
                if all(w % 8 >= 3 for w in t[r][min(i, j) - 1 : max(i, j)])
            ]
            sweeps.append(marks.index(mark) + 1)
        required = limits[1][1]
        # The buyer is entirely off the enrolled science route. Compare its
        # actual local issue ordinals and dates under a matched tracer ablation.
        senders = []
        for parents, pages, slots in ((joint, t, marks), (control, pilot, pm)):
            charges = []
            assert len(slots) >= required
            for m in slots[:required]:
                (u,) = [v for v in parents[(r, m)] if v[0] == k]
                assert pages[k][u[1] - 1] & 16 and pages[k][u[1] - 1] % 8 == chart[k][
                    0
                ].index(r)
                age = sum(y % 8 >= 3 for y in pages[k][: u[1]])
                index = u[1] - age
                charges.append((index, age))
            # Verify a bilateral cycle on both the combined and the
            # science-withdrawn preparation. K pays R on the third pulse, R
            # actually pays back, K signs that reply and issues the fourth.
            third = slots[2]
            (fourth,) = [n for n in parents[r, slots[3]] if n[0] == k]
            assert any(
                home == k
                and j < fourth[1]
                and any(p == r and loc > third for p, loc in pp)
                for (home, j), pp in parents.items()
            )
            senders.append(charges)
        assert [z[0] for z in senders[0]] == [z[0] for z in senders[1]]
        assert all(y[0] - x[0] == 3 for x, y in zip(senders[0], senders[0][1:]))
        duration = (limits[1][0] - limits[0][1], limits[1][1] - limits[0][0])
        ordinal = sweeps[1] - sweeps[0]
        if ratio is None:
            ratio = Fraction(ordinal, b - a)
        assert (b - a) * ratio == ordinal == 6
        assert limits == ([(1, 2), (6, 7)] if r == 608 else [(1, 2), (7, 8)])

        def dates(tape, indices):
            return [paid + sum(w % 8 >= 3 for w in tape[:i]) for i in indices]

        print(
            cut,
            r,
            k,
            "science credits",
            dates(t[r], events),
            "bare",
            dates(t0[r], old_events),
            "pilot brackets",
            limits,
            "elapsed open interval",
            duration,
            "bracketing emitter credit ages",
            ([v for _, v in senders[0]], [v for _, v in senders[1]]),
            "science tags",
            [t[r][i - 1] >> 3 & 3 for i in events],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    read()
