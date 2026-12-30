"""Pair all optical, pilot and detector tickets without native service or schedule dates."""

from collections import defaultdict, Counter
from functools import cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parent / "read.py"))
load, chart, payers = L["load"], L["chart"], L["incoming"]
Y, M = 32674307, 32676868
OPT, PILOT = 32676893, 32676871
SOURCE = 1940
REF = load(HERE / "pilot.json.gz")
CATCH = load(HERE.parent / "books.json.gz")
OPEN = L["P"]["panel"](
    L["BASE"]["cases"]["0/catch/None"]["cold"],
    L["BASE"]["rosters"][0],
    Counter(),
    Counter(),
)
# The independent optical catches priced Y's new exit towards IN.
OPEN[Y] = (0, chart(Y).index(L["IN"]))
BENDS = [
    [456, 463, 458, 501, 502],
    [445, 446, 441, 418, 423],
    [1824, 1831, 1826, 1989, 1990],
]
EXTRA = [43, 58, 63, 56, 45]


def detour(path, arc):
    i = path.index(arc[0])
    assert path[i + 2] == arc[-1] and not set(path).intersection(arc[1:-1])
    return path[:i] + arc + path[i + 3 :]


@cache
def paths(turn, n, mode):
    light = L["incident"](turn, 0, "shot")[:-1]
    assert light[-2:] == [OPT, M] and len(light) - 1 == (5168 if turn == 1 else 5170)
    if mode == "delay":
        assert turn == 1
        light = detour(light, EXTRA)
    pilot = REF
    for bend in BENDS[:n]:
        pilot = detour(pilot, bend)
    assert pilot[:2] == [SOURCE, 1943] and pilot[-2:] == [PILOT, M]
    assert len(pilot) - 1 == 5166 + 2 * n
    assert len(set(light)) == len(light) and len(set(pilot)) == len(pilot)
    assert set(light) & set(pilot) == {SOURCE, M}
    assert set(pilot).isdisjoint(set().union(*L["OLD"]["faces"]))
    assert all(L["OPT"]["working"](u) for u in light + pilot)
    if mode == "stop":
        light = light[: light.index(2011) + 1]
    if mode == "alone":
        pilot = pilot[:2]
    return light, pilot


def detector_paths(source):
    # Follow doors priced BEFORE the flight. Include the left-over work on
    # the reference arm, whose last three payers have already issued once.
    held = L["follow"](OPEN, L["reference"](source))
    ready = {u: h for u, (n, h) in held.items() if n}
    for u, v in zip(REF[-4:], REF[-3:]):
        assert u not in ready
        ready[u] = (chart(u).index(v) + 1) % 3
    result = []
    for first in (Y, PILOT):
        path = [M, first]
        while path[-1] in ready:
            u = path[-1]
            path.append(chart(u)[ready[u]])
            ready[u] = (ready[u] + 1) % 3
            assert len(path) < 40
        result.append(path)
    one, two = result
    assert set(one) & set(two) == {M}
    i = L["S"].index(source)
    assert set(one) & set(L["OUTS"]) == {L["OUTS"][i]}
    assert one.index(L["OUTS"][i]) == [6, 8, 8][i]
    assert not set(two) & set(L["OUTS"]) and two[-1] == 32670726
    return one, two


def forecast(source, turn, n, mode, reverse):
    light, pilot = paths(turn, n, mode)
    one, two = detector_paths(source)
    assert not (set(light) | set(pilot)) & set(L["reference"](source))
    assert set(one) & (set(light) | set(pilot)) == {M}
    if mode == "both" or mode == "delay":
        assert set(two) & (set(light) | set(pilot)) == set(pilot[-4:])
    words = defaultdict(bytearray)
    senders = payers(M)[::-1] if reverse else payers(M)

    def trace(path):
        for u, v in zip(path, path[1:]):
            words[u].append(chart(u).index(v))
            if v != M:
                words[v].append(3 + payers(v).index(u))

    # Science issue is first in the source book, independent of arrival order.
    trace(light)
    trace(pilot)
    dates = sorted(
        (len(p) - 1, senders.index(p[-2])) for p in (light, pilot) if p[-1] == M
    )
    assert len(dates) == (1 if mode in ("stop", "alone") else 2)
    # Each short continuation is disjoint from the other after M. A sender
    # uses up to three successive doors per visit. Equal arrivals both enter
    # the book before any payment. An earlier arrival alone enables issue 0.
    words[M].append(3 + dates[0][1])
    separate = len(dates) == 2 and dates[0][0] != dates[1][0]
    if len(dates) == 2 and not separate:
        words[M].append(3 + dates[1][1])
    trace(one)
    if separate:
        words[M].append(3 + dates[1][1])
    if len(dates) == 2:
        trace(two)
    assert words[SOURCE] == bytes((0, 1))
    return {str(u): v.hex() for u, v in words.items()}


def score(raw):
    words = bytes.fromhex(raw)
    assert words[0] >= 3
    if len(words) == 2:
        assert words[1] == 0
        return "single"
    assert len(words) == 4 and [x for x in words if x < 3] == [0, 1]
    return "together" if words[1] >= 3 else "apart"


def main():
    data = load(HERE / "books.json.gz")
    for s in L["S"]:
        assert L["route"](data["launch"][str(s)], s) == L["reference"](s)
    outcomes = defaultdict(dict)
    answers = {}
    assert len(data["head"]) == 18 and len(data["rows"]) == 54
    for label, head in data["head"].items():
        turn, n, mode, flip = label.split("/")
        turn, n, flip = int(turn), int(n), int(flip)
        for source in L["S"]:
            tail = data["rows"][f"{label}/{source}"]
            assert head.keys().isdisjoint(tail)
            assert head | tail == forecast(source, turn, n, mode, flip)
            answer = score(tail[str(M)])
            assert outcomes[turn, mode].setdefault(n, answer) == answer
            # These are the entire earlier detector books beyond the gate.
            before = CATCH["rows"][f"{turn}/0/shot/{L['IN']}/{source}"][2]
            assert all(tail[k] == v for k, v in before.items())
            rest = {k: v for k, v in tail.items() if k != str(M)}
            key = source, answer == "single", mode == "alone"
            assert answers.setdefault(key, rest) == rest
    assert outcomes == {
        (1, "both"): {i: "together" if i == 1 else "apart" for i in range(4)},
        (-1, "both"): {i: "together" if i == 2 else "apart" for i in range(4)},
        (1, "delay"): {i: "together" if i == 2 else "apart" for i in range(4)},
        (1, "stop"): {2: "single"},
        (1, "alone"): {2: "single"},
    }
    for s in L["S"]:
        for n in range(4):
            neg = data["rows"][f"-1/{n}/both/0/{s}"]
            assert neg == data["rows"][f"1/{n}/delay/0/{s}"]
            if n in (1, 2):
                for t in (1, -1):
                    assert (
                        score(data["rows"][f"{t}/{n}/both/1/{s}"][str(M)])
                        == outcomes[t, "both"][n]
                    )
    print(
        "54 paired trials. M reads coincidence at 5168 or 5170 independently of the three catches."
    )
    print("A two-contact detour erases the entire late distinction, including M.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
