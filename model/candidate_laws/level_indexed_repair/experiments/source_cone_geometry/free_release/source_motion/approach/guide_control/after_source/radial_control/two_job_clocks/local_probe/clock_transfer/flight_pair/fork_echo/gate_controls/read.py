"""Verify the held gate predictions, elapsed clock bounds and full-book witnesses."""

from bisect import bisect_left
from fractions import Fraction as Q
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ECHO = run_path(str(HERE.parent / "read.py"))
ASSIGN = run_path(str(HERE / "dating.py"))["assignment"]
LOAD = ECHO["load"]


def restore(old, packed):
    assert old.keys() == packed.keys()
    result = {}
    for h, text in old.items():
        prior = bytes.fromhex(text)
        bits = bytes.fromhex(packed[h])
        assert len(bits) == (len(prior) + 7) // 8
        value = int.from_bytes(bits, "little")
        assert value < 2 ** len(prior) and all(word < 128 for word in prior)
        result[h] = bytes(
            word | ((value >> j) & 1) << 7 for j, word in enumerate(prior)
        ).hex()
    return result


def weak_extension(graph, K, F, events, point):
    # A limiting dating may tie events. Interpolation with the strictly
    # ordered quarter-period witness gives valid dates arbitrarily near it.
    rate, zero, *sends = map(Q, point)
    fixed = {n: Q(j) for j, n in enumerate(K, 1)}
    fixed.update({n: zero + j * rate for j, n in enumerate(F, 1)})
    fixed.update(dict(zip(events, sends, strict=True)))
    dates = {}
    for n in TopologicalSorter(graph).static_order():
        low = max((dates[p] for p in graph[n]), default=Q(-2))
        dates[n] = fixed.get(n, low)
        assert dates[n] >= low
    a, b, c, end = sends
    return b - a + end - c, c - b


def certify_late(table, K, F, events, occ):
    graph = table[0]
    low, high = ECHO["clock_bounds"](graph, dict(zip(K, range(1, len(K) + 1))))
    a, b, c, end = events
    if occ == "1":
        assert high[F[10]] == 12 and low[c] == 129
        assert F[38] < b < F[39] and F[128] < c < F[129]
        assert low[a] == 39 and high[end] == 130
        # Y waits longer than both 89f and 117-29f, for its unknown
        # constant period f. Weight the second by 89/118 to cancel f.
        wait = Q(89 * 117, 118)
        cap = 91 - wait
        assert cap == Q(325, 118)
        high_travel = ("117/118", "129/118", "39", "4809/118", "129", "130")
        low_travel = ("129/128", "-65/64", "39", "39", "130", "130")
        max_wait = 91
    else:
        assert high[F[8]] == 9 and low[F[152]] == 151
        assert F[40] < b < F[41] and F[42] < c < F[43]
        assert low[a] == 40 and high[end] == 43
        # F153-F9 > K151-K9, so its period exceeds 142/144.
        wait = Q(71, 72)
        cap = 3 - wait
        assert cap == Q(145, 72)
        high_travel = ("71/72", "1/8", "40", "997/24", "1531/36", "43")
        low_travel = ("1", "-1", "40", "40", "43", "43")
        max_wait = 3
    assert weak_extension(graph, K, F, events, high_travel) == (cap, wait)
    assert weak_extension(graph, K, F, events, low_travel) == (0, max_wait)


def main():
    base = LOAD(HERE.parent.parent / "books.json.gz")
    assert base["14"] == base["18"]
    panel = base["14"]
    shots = {j: LOAD(HERE / f"14-both-{j}.json.gz") for j in (10, 16, 21)}
    assert shots[21] == LOAD(HERE / "18-both-21.json.gz")
    muted = LOAD(HERE / "14-no-reflection-21.json.gz")
    late = LOAD(HERE.parent / "14-both-39.json.gz")
    forecasts = {}
    bearings = {}
    total = 0
    for guide, group in panel["trials"].items():
        for occ, sample in group.items():
            y, f, o = sample["members"][-3:]
            for name, old in sample["runs"].items():
                key = f"{guide}/{occ}/{name}"
                table = ECHO["FLIGHT"]["ledger"](old, panel["roster"])
                graph, _, paired, issues = table

                def received(h, source):
                    return [paired[t] for t in issues[source] if paired[t][0] == h]

                K = received(o, sample["clocks"][str(o)])
                F = received(y, f)
                X = received(15, 8)
                outgoing = [t for t in issues[o] if paired[t][0] == y]
                incoming = [t for t in issues[y] if paired[t][0] == o]
                tickets = [(t, paired[t]) for t in outgoing + incoming]
                total += len(tickets)
                # The shutter forecasts use ONLY the unmarked signed tickets.
                same_interval = []
                for gate in (10, 16, 21, 39):
                    a = next(t for t in outgoing if t > K[gate - 1])
                    b = paired[a]
                    c = next(t for t in incoming if t > b)
                    prediction = (a, b, c, paired[c])
                    labelled = (
                        late[key]
                        if gate == 39
                        else restore(old["words"], shots[gate][key])
                    )
                    observed, dates = ECHO["shot"](
                        table, labelled, old, (y, f, o), (K, F), gate, "both"
                    )
                    assert observed == prediction
                    if gate == 21:
                        control = restore(old["words"], muted[key])
                        assert (
                            ECHO["shot"](
                                table,
                                control,
                                old,
                                (y, f, o),
                                (K, F),
                                gate,
                                "no-reflection",
                            )
                            is None
                        )
                    start, _, _, _, _, stop = dates
                    bearings[key, gate] = {f: "F", o: "O", sample["members"][1]: "P"}[
                        dates[3]
                    ]
                    assert (start, stop) == (
                        bisect_left(K, observed[0]),
                        bisect_left(K, observed[3]),
                    )
                    if start == stop and gate != 39:
                        same_interval.append(gate)
                    forecasts[key, gate] = (start, stop)
                    if key in ("ring/0/222/long", "ring/1/222/long") and gate == 39:
                        certify_late(table, K, F, observed, occ)
                assert same_interval
                for quarters, strict in ((0, False), (1, True), (2, False)):
                    ASSIGN(graph, tickets, (K, F, X), quarters, strict)
    assert len(forecasts) == 32 * 4 and total == 4042
    assert Q(325, 118) / 86 < Q(321, 10000)
    for gate, expected in ((21, ((22, 32), (21, 21))), (39, ((40, 42), (39, 129)))):
        assert tuple(forecasts[f"ring/{s}/222/long", gate] for s in (0, 1)) == expected
    for guide in ("ring", "bypass"):
        for funding in ("222", "233"):
            for history in ("long", "short", "reverse", "withheld"):
                pairs = [
                    "".join(
                        bearings[f"{guide}/{s}/{funding}/{history}", gate]
                        for s in (0, 1)
                    )
                    for gate in (10, 16, 21, 39)
                ]
                expected = ["FP", "FP", "FP" if funding == "222" else "FF", "OF"]
                if guide == "bypass":
                    expected = ["FF", "FF", "FF", "OO"]
                assert pairs == expected
    print(
        "96 new tagged predictions; an echo inside one K interval in all 32 preparations."
    )
    print(
        "Ring 222/long, K21 / K39 (send, receive): vacant (22,32)/(40,42); occupied (21,21)/(39,129)."
    )
    print(
        "4042 direct tickets; sharp stationary symmetric leg range (0,1/2) independently per source."
    )
    print(
        "Variable late travel difference lies strictly between -145/72 and 325/118 K periods."
    )
    print(
        "Late occupied excess mirror wait exceeds 10059/118 K periods for unknown affine F clocks."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
