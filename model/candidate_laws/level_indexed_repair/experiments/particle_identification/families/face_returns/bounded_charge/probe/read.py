"""Read the drive, the arrivals and both work catchers from local paid words."""

from collections import Counter, defaultdict
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PROFILE = runpy.run_path(str(HERE.parent / "profile.py"))
FIELD = runpy.run_path(str(HERE.parents[3] / "joint/collective_field/read.py"))
GUIDES = PROFILE["GUIDES"]
TIP, L, R, M = (3214, 3215), (3037, 3036), (3397, 3396), (3582, 3583)
SWITCHES = {"off": (), "both": (0, 1), "odd": (0,), "even": (1,)}


def histories(frames, roster):
    local = defaultdict(list)
    payments = Counter()
    for frame in frames:
        entries, paid = FIELD["read_books"](frame, roster)
        for u, words in entries.items():
            local[u].extend(words)
        for (u, v, tag), n in paid.items():
            assert tag == 0
            payments[u, v] += n
    return dict(local), payments


def swapped(local):
    return {
        u ^ 1: [(event, v ^ 1, tag) for event, v, tag in words]
        for u, words in local.items()
    }


def main():
    names, rows, q, _ = PROFILE["study"]()
    sink = 2 * len(names)
    for u, doors in rows.items():
        assert q[u ^ 1] == -q[u]
        assert rows[u ^ 1] == [v ^ 1 if v != sink else sink for v in doors]
        assert sorted(rows[u ^ 1]) == [
            v ^ 1 if v != sink else sink for v in sorted(doors)
        ]
    assert [names[u // 2] - 3 * 4**202 for u in (TIP[0], L[0], R[0], M[0])] == [
        994,
        995,
        1006,
        1007,
    ]
    data = FIELD["load"](HERE / "books.json.gz")
    assert len(data) == 2
    results = []
    for priority, groups in enumerate(data):
        roster = {
            str(u): [
                doors,
                sorted((v for v in doors if v in rows), reverse=bool(priority)),
            ]
            for u, doors in rows.items()
        }

        def prices(panel, sites):
            assert set(panel) == {str(u) for u in sites}
            return {u: FIELD["price"](panel[str(u)], roster, u) for u in sites}

        assert set(groups) == set(SWITCHES)
        values, logs = {}, {}
        for setting, lanes in SWITCHES.items():
            group = groups[setting]
            _, drive = histories(group["drive"], roster)
            assert drive == Counter(
                edge for j in lanes for edge in ((R[j], TIP[j]), (TIP[j], L[j]))
            )
            before = prices(group["before"], (*TIP, *L, *M))
            for j in (0, 1):
                assert (
                    q[R[j]] == 0
                    and before[L[j]][0] == int(j in lanes)
                    and before[M[j]][0] == 0
                )
                assert before[TIP[j]] == (
                    1,
                    rows[TIP[j]].index(R[j] if j in lanes else L[j]),
                )
            samples = group["sources"]
            assert set(samples) == {"blank", "+", "-"}
            blank = samples["blank"]
            assert blank["science"] == [] and blank["arrival"] == {}
            reference = prices(blank["catchers"], (*L, *M))
            assert all(reference[u] == before[u] for u in reference)
            for j, (label, g) in enumerate(zip(("+", "-"), GUIDES, strict=True)):
                sample = samples[label]
                trace = sample["science"]
                signal = (*g, R[j], M[j]) if j in lanes else (*g, L[j])
                for u in signal:
                    assert not PROFILE["LEVELS"]["drains"](202, 2 * names[u // 2])
                assert len(trace) == len(signal) - 1
                signed = Counter({g[0]: q[g[0]]})
                for k, (frame, u, v) in enumerate(
                    zip(trace, signal[:-1], signal[1:], strict=True)
                ):
                    words, paid = histories([frame], roster)
                    assert paid == {(u, v): 1} and words == {
                        u: [("out", v, 0)],
                        v: [("in", u, 0)],
                    }
                    signed[u] -= q[v]
                    signed[v] += q[v]
                    if k < 4:
                        assert {
                            h: (a + 1) % 3 - 1 for h, a in signed.items() if a % 3
                        } == {v: q[g[0]]}
                arrival = prices(sample["arrival"], TIP)
                assert arrival[TIP[j]] == (2, before[TIP[j]][1])
                assert arrival[TIP[1 - j]] == before[TIP[1 - j]]
                out = prices(sample["catchers"], (*L, *M))
                change = tuple(
                    sum(out[u][0] - reference[u][0] for u in pair) for pair in (L, M)
                )
                assert change == ((0, 1) if j in lanes else (1, 0))
                values[setting, label] = change
                combined, _ = histories(group["drive"] + trace, roster)
                logs[setting, label] = combined
                assert combined[TIP[j]] == (
                    [("in", R[j], 0), ("out", L[j], 0)] if j in lanes else []
                ) + [("in", g[-2], 0), ("out", signal[5], 0)]
        for left, right in (
            ("off", "off"),
            ("both", "both"),
            ("even", "odd"),
            ("odd", "even"),
        ):
            assert swapped(logs[left, "+"]) == logs[right, "-"]
        results.append(values)
    assert results[0] == results[1]
    for setting in SWITCHES:
        print(
            setting,
            "near/far holding increments:",
            results[0][setting, "+"],
            results[0][setting, "-"],
        )
    print(
        "All scientific words match under the corresponding swap of the two register lanes."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for a verified replay.")
    main()
