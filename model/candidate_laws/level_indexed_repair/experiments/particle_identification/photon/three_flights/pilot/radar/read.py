"""Reconstruct the two observer calendars, optical path and causal return."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))
peers = LAB["d"]["peers"]
C, G, S = 160, 1943, 1940
load = LAB["load"]


@cache
def inputs(home, reverse):
    if home == C:
        return (1601, 417, 167) if reverse else (417, 1601, 167)
    return sorted(
        u for u in peers(home) if not LAB["previous"]["OLD"]["GRID"]["drains"](202, u)
    )


def signed(raw, reverse):
    log, sent, received = {}, defaultdict(list), defaultdict(list)
    for hs, tape in raw.items():
        h = int(hs)
        page = []
        for i, value in enumerate(bytes.fromhex(tape)):
            op, tag = value % 8, value // 8
            if op < 3:
                u = peers(h)[op]
                sent[h, u].append((i, tag))
                page.append(("out", u, tag))
            else:
                u = inputs(h, reverse)[op - 3]
                received[u, h].append((i, tag))
                page.append(("in", u, tag))
        log[h] = page
    assert sent.keys() == received.keys()
    parents = {}
    for (u, v), lane in sent.items():
        for (a, t), (b, s) in zip(lane, received[u, v], strict=True):
            assert t == s
            parents[v, b] = (u, a)
    return log, parents


def positions(page, side, peer):
    return [i for i, (s, p, _) in enumerate(page) if (s, p) == (side, peer)]


def first_marked(page, side, peer):
    return next(i for i in positions(page, side, peer) if page[i][2])


def source_date(page, i):
    return sum(j <= i for j in positions(page, "in", 1936))


def detector_date(page, i):
    # The pilot is the closing door. A short pilot leaves late events undated.
    pilots = positions(page, "in", 167)
    return next((n for n, j in enumerate(pilots, 1) if j >= i), None)


def check(key, raw, original):
    name, trigger, tick, wait, rev, mode = key.split("/")
    tick, wait, rev = int(tick), int(wait), bool(int(rev))
    log, parents = signed(raw, rev)
    plain = {h: [(s, p) for s, p, _ in page] for h, page in log.items()}
    optical = LAB["targets"][name]
    before = LAB["unpack"](original, rev)
    if mode != "no-science":
        LAB["path"](plain, optical)
        LAB["path"](before, optical)
        # Original feedback after detection can change subsequent payments.
    else:
        assert plain[optical[1]] == [("in", S)]
    LAB["path"](plain, LAB["BASE"], (G,))
    pg, pc = log[G], log[C]
    (emit,) = positions(pg, "out", 1938)
    assert source_date(pg, emit) == tick
    assert all(s == "out" for s, _, _ in log[1936])
    assert len(positions(pg, "in", 1936)) == 48
    assert len(positions(pc, "in", 167)) == (4 if mode == "short" else 48)
    (ref,) = positions(pc, "in", 1601)
    sci = positions(pc, "in", 417)
    assert len(sci) == int(mode != "no-science")
    r = detector_date(pc, ref)
    a = detector_date(pc, sci[0]) if sci else None
    replies = positions(pc, "out", 167)
    returned = [i for i in positions(pg, "in", S) if pg[i][2]]
    if mode in ("short", "mute") or (mode == "no-science" and trigger == "science"):
        assert not replies and not returned
        return a, r, None
    (reply,) = replies
    (ack,) = returned
    start = ref if trigger == "reference" else sci[0]
    assert start < reply
    assert sum(start < i < reply for i in positions(pc, "in", 167)) == wait + 1
    # Every reporter on the reverse route received the marked return before
    # issuing its first marked payment to the next station.
    back = LAB["CLOSING"][::-1] + [G]
    issue = reply
    for u, v, z in zip(back, back[1:], back[2:]):
        receipt = first_marked(log[v], "in", u)
        assert parents[v, receipt] == (u, issue)
        issue = first_marked(log[v], "out", z)
        assert receipt < issue
    assert parents[G, ack] == (S, issue)
    return a, r, source_date(pg, ack)


def main():
    archive = load(HERE / "returns.json.gz")
    old = load(HERE.parent / "clock.json.gz")
    dates = {}
    for key, raw in archive.items():
        name, trigger, tick, wait, rev, mode = key.split("/")
        original = old[f"{name}/{tick}/6/0/{rev}"]
        dates[name, trigger, int(tick), int(wait), int(rev), mode] = check(
            key, raw, original
        )
    names = set(k[0] for k in dates)

    # Learn the clock relation from two reference firings on the shortest arm.
    def template(t):
        _, b, ack = dates["g0", "reference", t, 0, 0, "on"]
        return Fraction(t + ack, 2), b, ack - t

    x, y, latency = template(1)
    u, v, other = template(5)
    rate = (v - y) / (u - x)
    origin = y - rate * x
    assert latency == other and rate > 0
    transit = dates["g0", "reference", 1, 0, 0, "on"][2] - y
    # The last difference includes relay service and the chosen clock origins.
    for (name, trigger, t, wait, rev, mode), (s, r, ack) in dates.items():
        if mode == "short":
            assert r is None and s is None
            continue
        if trigger == "reference" and ack is not None:
            assert r == rate * Fraction(t + ack - wait, 2) + origin
            assert ack - t - wait == latency
        if ack is not None:
            assert ack == (s if trigger == "science" else r) + transit + wait
        if mode == "local-source":
            assert (s, r, ack) == dates[name, trigger, t, wait, rev, "on"]
        if mode == "on" and not wait:
            other = dates[name, trigger, t, wait, 1 - rev, mode]
            assert other == (s, r, ack)
            if ack is not None:
                assert (
                    s - dates["g0", trigger, t, wait, rev, mode][0]
                    == (len(LAB["targets"][name]) - 17) // 2
                )
    # The reference-only report cannot date a science pulse on a new guide.
    same_a = archive["g0/reference/1/0/0/on"]
    same_b = archive["s4.1/reference/1/0/0/on"]
    assert same_a["1943"] == same_b["1943"]
    assert dates["g0", "reference", 1, 0, 0, "on"][0] == 8
    assert dates["s4.1", "reference", 1, 0, 0, "on"][0] == 12
    # A source-side calculation after a tagged science return, independent
    # of route length. Compare two distinct arrivals in one terminal journal.
    for (name, trigger, t, wait, rev, mode), (s, r, ack) in dates.items():
        if trigger == "science" and ack is not None:
            assert s - r == ack - wait - t - latency
    assert dates["g0", "reference", 3, 0, 0, "no-science"] == (None, 10, 26)
    print(
        "Reference round trip",
        latency,
        "source pilot ticks; gain",
        rate,
        "offset",
        origin,
    )
    print(
        "Return date at 1943 equals 160 receipt date plus",
        transit,
        "plus any extra wait",
    )
    print("Optical arm, date at 160, echo at 1943")
    for name in sorted(names):
        s, _, ack = dates[name, "science", 3, 0, 0, "on"]
        print(name, s, ack)
    print(len(dates), "exposures checked with both signed routes")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
