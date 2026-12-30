"""Reconstruct response to the same incoming probe from A and both recipients."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
parent = run_path(str(HERE.parent / "read.py"))
guide = parent["guide"]
load, diff, bare, book = (parent[k] for k in ("load", "difference", "bare", "book"))
A, B, INLET = (guide[k] for k in ("A", "B", "INLET"))
rail = [
    32670731,
    32670746,
    32670741,
    32670742,
    32670737,
    32670832,
    32670793,
    32670798,
    32670795,
    32670836,
    32670843,
    32670846,
    32670841,
    32670818,
    32670773,
    32670774,
    32670769,
    33358408,
    33358415,
    33358410,
    33358453,
    33358454,
    33358451,
    33358356,
    33358359,
]
C = rail[0]
lengths = (13, 19, 25)
detour = (32674332, 32674323, 32674326, 32674325, 32674330, 32674335)


def settings(extra=False):
    if extra:
        for which, length in ((2, 22), (3, 17)):
            yield "tie", which, length
            yield "detour", which, 19
        return
    for which in (2, 3):
        for length in (0, *lengths):
            for role in ("live", "local"):
                yield role, which, length
        yield "unmarked", which, 19
    for length in lengths:
        yield "relay", 0, length
        yield "pilot", 0, length


def local(words, chart, u):
    return [
        ("in", chart[str(u)][1][b % 8 - 3])
        if b % 8 >= 3
        else ("out", chart[str(u)][0][b % 8])
        for b in bytes.fromhex(words.get(str(u), ""))
    ]


def step_counts(paths):
    return Counter(edge for path in paths for edge in zip(path, path[1:]))


def check():
    old = load(HERE.parents[2] / "shared_analyzer/releases.json.gz")
    base = load(guide["VERTEX"]["standard"]["PAIRED"] / "books.json.gz")
    ref = load(HERE.parent / "books.json.gz")["runs"]
    sites = base["sites"]
    weights = guide["VERTEX"]["signed"]["effective_meter"](sites[:12])
    assert [weights[i] for i in (8, 9)] == [1, -1]
    routes = old["paths"]
    assert [len(routes[i]) - 1 for i in (2, 3)] == [22, 17]
    joined = routes[3][1]
    assert joined == routes[2][6] == 33360898 and routes[2][6:] == routes[3][1:]
    assert not set(rail) & set(routes[2] + routes[3])
    result = {}
    for extra, filename in ((False, "books"), (True, "held")):
        data = load(HERE / f"{filename}.json.gz")
        inspect(data, extra, sites, ref, routes, result)
    for role, side in (("live", 2), ("live", 3), ("relay", 0), ("pilot", 0)):
        print(role, side, [result[0, role, side, n] for n in lengths])
    return result


def inspect(data, extra, sites, ref, routes, result):
    assert len(data) == 2
    for priority, arm in enumerate(data):
        chart = arm["chart"]
        cases = arm["cases"]
        assert set(cases) == {f"{role}/{side}/{n}" for role, side, n in settings(extra)}
        for role, which, length in settings(extra):
            row = cases[f"{role}/{which}/{length}"]
            original = ref[f"{priority}/source/joint/{which or 2}/in/stopped"]
            assert bare(row["source"]) == (
                {} if role == "local" else bare(original["source"])
            )
            if role not in ("unmarked", "local"):
                assert row["source"] == original["source"]
            assert bare(row["field"]) == guide["tickets"]([B, A], chart)
            trajectory = book(book(row["source"], row["field"]), row["payments"])
            probe_marks = (length,) if role == "tie" else lengths
            flags = (
                (
                    {sites[1]: 1, sites[4]: 2}
                    | {u: 4 for u in sites[6:12]}
                    | {rail[j - 1]: 8 for j in probe_marks}
                )
                if role != "unmarked"
                else {}
            )
            recovered = parent["origins"](trajectory, chart, flags)
            assert recovered.get(str(A)) == row["page"]
            writer = [sites[which], 2] if role in ("live", "tie", "detour") else None
            assert row["page"] == writer
            if role == "unmarked":
                assert bare(trajectory) == trajectory
            accounts = {}
            for u in map(int, row["payments"]):
                accounts[u] = local(row["payments"], chart, u)
            arrivals = [src for action, src in accounts[A] if action == "in"]
            payouts = [dst for action, dst in accounts[A] if action == "out"]
            assert len(arrivals) == len(payouts)
            if role == "tie":
                assert [v[0] for v in accounts[A]] == ["in", "in", "out", "out"]
            else:
                assert accounts[A] == [
                    event
                    for src, dst in zip(arrivals, payouts, strict=True)
                    for event in (("in", src), ("out", dst))
                ]
            # A has one resident after the inward drive, and no science grant
            # is placed there. Exactly one arrival makes one scheduled payout
            # affordable, before the next incoming payment.
            inputs = []
            if role != "pilot":
                line = routes[3][1:] if role == "relay" else routes[which]
                if role == "detour":
                    i = line.index(detour[0])
                    assert line[i + 1] == detour[-1]
                    line = line[:i] + list(detour) + line[i + 2 :]
                    assert len(line) - 1 == {2: 26, 3: 21}[which]
                inputs.append(line)
            if length:
                inputs.append(list(reversed(rail[:length])) + [A])
            if len(inputs) == 2:
                # Predict only the order from the two independently counted paths.
                science, probe = (len(z) - 1 for z in inputs)
                if science != probe:
                    assert arrivals == ([C, INLET] if probe < science else [INLET, C])
                else:
                    assert role == "tie"
            assert Counter(arrivals) == Counter(path[-2] for path in inputs)
            assert payouts == [B, C][: len(arrivals)]
            expected = step_counts(inputs + [[A, B, guide["D"]]])
            if len(inputs) == 2:
                expected.update(step_counts([[A, C, chart[str(C)][0][2]]]))
            paid = Counter(
                (u, v)
                for u, words in accounts.items()
                for direction, v in words
                if direction == "out"
            )
            assert paid == expected
            for v in payouts:
                assert ("in", A) in accounts[v]
            if not length:
                assert (
                    row["payments"] == original["flight"]
                    if role == "live"
                    else bare(row["payments"]) == bare(original["flight"])
                )
                continue
            if role == "tie":
                continue
            j = arrivals.index(C)
            price = 1 if payouts[j] == B else -1
            result[priority, role, which, length] = price
            if role in ("live", "local", "unmarked"):
                expected_sign = (
                    1 if length == 13 or (length == 19 and which == 2) else -1
                )
                assert price == expected_sign
            if role == "detour":
                assert price == 1
        if not extra:
            for i in (2, 3):
                assert (
                    bare(cases[f"live/{i}/19"]["payments"])
                    == cases[f"unmarked/{i}/19"]["payments"]
                )
                assert bare(cases[f"live/{i}/19"]["payments"]) == bare(
                    cases[f"local/{i}/19"]["payments"]
                )
            assert [result[priority, "pilot", 0, n] for n in lengths] == [1, 1, 1]


def classify(payments, chart):
    # The only input to the decision is A's local four-event sequence.
    code = tuple(local(payments, chart, A))
    first = ("in", C)
    other = ("in", INLET)
    b, c = ("out", B), ("out", C)
    return {
        (first, b, other, c): "B",
        (other, b, first, c): "C",
        (other, first, b, c): "T",
    }[code]


def blind(label):
    cases = load(HERE / f"{label}.json.gz")
    control = load(HERE / "blind.json.gz")
    lead = {"blind": None, "odd": [33358337, 32670720], "even": [32670720, 33358337]}[
        label
    ]

    def arrival(n):
        # Both paths end at even A. Only the first waiting visit can differ.
        return n + int(n % 2 == int(label != "even"))

    old = load(HERE.parents[2] / "shared_analyzer/releases.json.gz")
    routes = old["paths"]
    source = load(HERE.parent / "books.json.gz")["runs"]
    assert len(cases) == 2
    settings = {"CC": (3, False), "TC": (3, True), "BT": (2, False), "BB": (2, True)}
    for priority, arm in enumerate(cases):
        chart = arm["chart"]
        rows = arm["cases"]
        assert len(rows) == 16
        for code, (side, bend) in settings.items():
            actual = "detour" if bend else "live"
            copy = "local_bend" if bend else "local"
            live = source[f"{priority}/source/joint/{side}/in/stopped"]
            names = []
            for n in (21, 22):
                record = rows[f"{actual}/{side}/{n}"]
                fresh = rows[f"{copy}/{side}/{n}"]
                names.append(classify(record["payments"], chart))
                assert (
                    record["source"] == bare(live["source"]) and fresh["source"] == {}
                )
                for row in (record, fresh):
                    assert row["page"] is None
                    expected = guide["tickets"]([B, A], chart)
                    if lead:
                        expected = book(expected, guide["tickets"](lead, chart))
                        assert not set(map(str, lead)) & (
                            row["source"].keys() | row["payments"].keys()
                        )
                    assert row["field"] == expected
                    full = book(book(row["source"], row["field"]), row["payments"])
                    assert full == bare(full) and not parent["origins"](full, chart, {})
                assert (record["field"], record["payments"]) == (
                    fresh["field"],
                    fresh["payments"],
                )
                path = routes[side]
                if bend:
                    j = path.index(detour[0])
                    assert path[j + 1] == detour[-1]
                    path = path[:j] + list(detour) + path[j + 2 :]
                assert (
                    len(path) - 1
                    == {(2, False): 22, (2, True): 26, (3, False): 17, (3, True): 21}[
                        side, bend
                    ]
                )
                d = arrival(n) - arrival(len(path) - 1)
                assert names[-1] == ("T" if d == 0 else "B" if d < 0 else "C")
                ref = control[priority]["cases"][f"{actual}/{side}/{n}"]
                assert record["source"] == ref["source"]
                if label == "odd":
                    assert record["payments"] == ref["payments"]
                paid = Counter(
                    (int(u), v)
                    for u in record["payments"]
                    for op, v in local(record["payments"], chart, int(u))
                    if op == "out"
                )
                assert paid == step_counts(
                    [
                        path,
                        list(reversed(rail[:n])) + [A],
                        [A, B, guide["D"]],
                        [A, C, chart[str(C)][0][2]],
                    ]
                )
            expected_code = code if label == "even" or code in ("CC", "BB") else "TT"
            assert "".join(names) == expected_code
    print(
        label,
        "CC TC BT BB" if label == "even" else "CC TT TT BB",
        "on both priorities. All fresh replacements match.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    for label in ("blind", "odd", "even"):
        blind(label)
