"""Two passive markers, one driver. See TWIN_RETURN.md for the observable claims."""

from collections import defaultdict, deque
from hashlib import sha256
from itertools import groupby, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "acquire_twin_return.py"))
B = run_path(str(HERE / "pilot_report.py"))
G = B["G"]
K, L, R = 4025, 4224, 4228
A, M, C = T["INNER"]
SITES = {474962: [6278, 5382, 894, 5084, 5088], 315: [3610, 6386, 1444, 4030, 5084]}
DIGEST = "2ef662f0d158ca1d514f47bca13c25bfe0062133070deedf45da383e0bcd89b2"


def unmarked(w):
    return {u: bytes(k % 8 for k in row) for u, row in w.items()}


def prepare(sites, mute, graph, source, pre, reference):
    """Recheck both earlier contacts and new labels at every opening batch."""
    links, slots, _ = graph
    mapping = {u: [-v for v in links[u]] + slots[u] for u in links}
    marks = dict(zip(sites, [1, 2, 4, 8, 0 if mute else 16], strict=True))
    state = {u: (0, marks.get(u, 0), (0,) * 10) for u in links}
    for batch, old in zip(pre, reference, strict=True):
        assert unmarked(B["unpack"](batch)) == unmarked(B["unpack"](old))
        G["P"]["replay"](state, batch, mapping)
    start = {}
    for u, (stock, door, _, credit) in source.items():
        assert state[u][0] == credit
        start[u] = stock, door, state[u][1]
    for u in (5084, 5088):
        assert source[u][0] == 1 and source[u][3] == 0
        for bit in (8, 16):
            if marks.get(u, 0) == bit:
                assert {v for v, s in start.items() if s[2] & bit} == {u}
    return start


def forward(start, graph, arm, n):
    """Visit bound only. Neither detector nor source reader takes a visit index."""
    links, slots, rev = graph
    assert start[K][0] == 1 and n >= 48
    assert all(start[u][0] == 0 for u in arm)
    local = {}
    words = defaultdict(bytearray)
    earliest = {}
    live = {K}
    for step in range(1, 33):
        pending = defaultdict(list)
        for u in live:
            cash, d, m = local.get(u, start[u])
            if u == K and step == 1:
                cash += n
            assert cash > 1
            for _ in range(min(3, cash - 1)):
                words[u].append(m * 8 + d)
                v = links[u][d]
                if v in links:
                    pending[v].append((u, m))
                cash -= 1
                d = (d + 1) % 3
            assert (u == K or cash == 1) and (u != K or step == 31 or cash > 1)
            local[u] = cash, d, m
        live = {K} if step % 2 == 0 else set()
        for v, row in pending.items():
            if v not in local:
                cash, d, m = start[v]
                cash += int(v in arm)
            else:
                cash, d, m = local[v]
            earliest.setdefault(v, step)
            for u, b in sorted(row, reverse=rev):
                words[v].append(8 * b + 3 + slots[v].index(u))
                m |= b
                cash += 1
            local[v] = cash, d, m
            if cash > 1:
                live.add(v)
    return {u: bytes(w) for u, w in words.items()}, earliest


def influence(graph, vacant, earliest):
    # Full loading maximizes cumulative issues through every door at every cut.
    # One seat first needs an intake. An effect there must still reach K.
    _, slots, _ = graph
    d = {K: 0}
    q = deque([K])
    while q:
        u = q.popleft()
        for v in slots[u]:
            if v not in d:
                d[v] = d[u] + 1
                q.append(v)
    assert len(vacant) == 59 and all(d[u] == 3 for u in T["INNER"])
    reach = {
        u: (earliest[u], d[u])
        for u in vacant
        if u in earliest and earliest[u] + d[u] <= 30
    }
    assert reach == {
        4230: (5, 3),
        4232: (13, 5),
        4640: (19, 5),
        4646: (7, 3),
        4650: (11, 3),
        4652: (19, 5),
    }
    assert set(reach) == set(T["SIX"])
    touched = {u: earliest[u] for u in vacant - set(reach) if u in earliest}
    assert touched == {4654: 31} and d[4654] == 7


def intake(row):
    return [
        list(g)
        for received, g in groupby(range(1, len(row) + 1), lambda i: row[i - 1] > 0)
        if received
    ]


def sources(row, other):
    """At 4228 and, if needed, 4437. Input signs only. Return consumed prefixes."""
    pilots = []
    cut = 0
    for block in intake(row):
        pilots.append({row[i - 1] for i in block})
        assert K in pilots[-1]
        if len(pilots) == 7:
            cut = block[-1] + 1
            assert row[cut - 1] < 0
            break
    a = 4027 in pilots[6]
    b = 4437 in pilots[5]
    ends = [(R, cut)]
    if b:
        fifth = [i for i, v in enumerate(other, 1) if v > 0][4]
        c = other[fifth - 1] == 4650
        ends.append((4437, fifth))
    else:
        c = 4437 in pilots[6]
    return (a, b, c), ends


def forecast(a, b, c):
    if b:
        return ((11, (L,) if a or c else (L, R)),) * 2
    if c:
        return (10, (L, R)), (14, (R,))
    if a:
        return (10, (L,)), (14, (R,))
    return (9, (R,)), (15, (L,))


def detector(word, slots, bit):
    """Local data at 4025 only. Turn counts and payer sets ignore intake priority."""
    turns = 0
    hits = []
    for i, w in enumerate(word, 1):
        if w % 8 < 3:
            if hits:
                break
            turns += 1
        elif (w >> 3) & bit:
            hits.append((slots[w % 8 - 3], i))
    if not hits:
        return None, []
    assert turns % 3 == 0
    return (turns // 3, tuple(sorted(u for u, i in hits))), [(K, i) for u, i in hits]


def ancestors(pred, e):
    seen = set()
    stack = [e]
    while stack:
        v = stack.pop()
        if v not in seen:
            stack.extend(pred[v])
            seen.add(v)
    return seen


def origins(site, bit, w, pred, order):
    """Possible last departures from the marker on all retention/copy paths."""
    packets = {}
    have = defaultdict(set)
    for e in order:
        u, i = e
        k = w[u][i - 1]
        if not (k >> 3) & bit:
            continue
        if k % 8 < 3:
            packets[e] = {e} if u == site else have[u].copy()
            assert packets[e]
        else:
            have[u].update(packets[pred[e][-1]])
    return packets


def first_direct(contact, side, w, signed, bit):
    for j, block in enumerate(intake(signed[contact]), 1):
        for i in block:
            if signed[contact][i - 1] == side and (w[contact][i - 1] >> 3) & bit:
                return j, (contact, i)
    raise AssertionError("missing direct report")


def source_issues(w, signed, pred, order, bit):
    """Issues of 4865 needed on every possible copy path."""
    have = {}
    packets = {}
    site = 5084 if bit == 8 else 5088
    have[site] = frozenset()
    for e in order:
        u, i = e
        m = w[u][i - 1]
        if not ((m >> 3) & bit):
            continue
        if signed[u][i - 1] < 0:
            packets[e] = have[u] | ({e} if u == 4865 else set())
        else:
            origins = packets[pred[e][-1]]
            have[u] = origins if u not in have else have[u] & origins
    return packets


def compare_paths(w, signed, pred, order, a, c):
    """Sent through the same two marked departures. No source-clock conversion."""
    dates = []
    for bit, i in [(8, 2), (16, 8)]:
        required = source_issues(w, signed, pred, order, bit)
        assert signed[4865][i - 1] == -4646
        assert i == next(
            j
            for j, x in enumerate(w[4865], 1)
            if signed[4865][j - 1] == -4646 and x >> 3 & bit
        )
        row = []
        for u, v in ((L, 4433), (R, 4437), (R, K)):
            if (u, v, bit, a, c) == (R, 4437, 16, False, False):
                assert not any(
                    x == v and m >> 3 & bit
                    for x, m in zip(signed[u], w[u], strict=True)
                )
                row.append(None)
                continue
            t, e = first_direct(u, v, w, signed, bit)
            assert required[pred[e][-1]] == {(4865, i)}
            row.append(t)
        # K's first intake can contain two copies. Check both independently.
        for block in intake(signed[K]):
            hits = [j for j in block if w[K][j - 1] >> 3 & bit]
            if hits:
                for j in hits:
                    assert required[pred[K, j][-1]] == {(4865, i)}
                row.append(sum(v < 0 for v in signed[K][: hits[0]]) // 3)
                break
        dates.append(row)
    pairs = list(zip(*dates, strict=True))
    if c:
        assert pairs == [(9, 14), (10, 14), (11, 15), (10, 14)]
    elif a:
        assert pairs == [(10, 14), (11, 14), (11, 15), (10, 14)]
    else:
        assert pairs == [(10, 14), (9, None), (10, 16), (9, 15)]


def receipts(graph, w, arm):
    links, slots, _ = graph
    signed = {
        u: [-links[u][v % 8] if v % 8 < 3 else slots[u][v % 8 - 3] for v in row]
        for u, row in w.items()
    }
    pred, order = G["P"]["ORIG"]["GRAPH"](signed)
    bits, cut = sources(signed[R], signed[4437])
    assert bits == tuple(u in arm for u in T["INNER"])
    expected = forecast(*bits)
    if not bits[1]:
        compare_paths(w, signed, pred, order, bits[0], bits[2])
    # Each of the three observers gets exactly one K payment per group.
    # A return can be dated at the payer without using K's book.
    issued = {}
    for u in slots[K]:
        tick = 0
        received = False
        for i, v in enumerate(signed[u], 1):
            if v > 0:
                if not received:
                    received = True
                    tick += 1
            else:
                received = False
                if v == -K:
                    issued[u, i] = tick
        assert tick == 16 and all(
            sum(signed[u][i - 1] == K for i in b) == 1 for b in intake(signed[u])
        )
    for u, j in cut:
        assert all(not (m >> 3) & 24 for m in w[u][:j])
    for idx, (site, bit) in enumerate([(5084, 8), (5088, 16)]):
        result, hits = detector(w[K], slots[K], bit)
        assert result == expected[idx]
        packet = origins(site, bit, w, pred, order)
        first_issue = next(i for i, v in enumerate(signed[site], 1) if v < 0)
        assert signed[site][first_issue - 1] == -4865
        turn_start = [i for i, v in enumerate(signed[K], 1) if v < 0][
            3 * (result[0] - 1)
        ]
        assert set(cut) <= ancestors(pred, (K, turn_start))
        for hit in hits:
            sender = pred[hit][-1]
            assert set(cut) <= ancestors(pred, sender)
            assert issued[sender] == result[0]
            choices = packet[sender]
            assert (site, first_issue) in choices
            if site == 5084 and M in arm:
                assert choices == {(5084, 2), (5084, 4)}
                assert signed[5084][3] == -4861
            else:
                assert len(choices) == 1
        # Bound the causal forecast at the first individual marked receipt,
        # even when the intake contains two copies.
        assert set(cut) <= ancestors(pred, hits[0])
        if bit == 8 and not bits[1] and not bits[2]:
            assert signed[site][:2] == [4861, -4865]
            for u, v, j in [(L, 4433, 10), (R, 4437, 11 if bits[0] else 9)]:
                tick, e = first_direct(u, v, w, signed, bit)
                assert tick == j and packet[pred[e][-1]] == {(5084, 2)}
            # Direct outside receipts, compared to a copy relayed by K.
            left = first_direct(L, 4433, w, signed, bit)[1]
            right = first_direct(R, 4437, w, signed, bit)[1]
            early, late = (left, right) if bits[0] else (right, left)
            date, via = first_direct(late[0], K, w, signed, bit)
            assert date == 10 + int(bits[0])
            assert early in ancestors(pred, hits[0])
            assert hits[0] in ancestors(pred, via)
            assert hits[0] not in ancestors(pred, pred[late][-1])
            departures = []
            for u in (early[0], late[0]):
                depart = next(
                    i for i, x in enumerate(w[u], 1) if x % 8 < 3 and x >> 3 & bit
                )
                departures.append((u, depart))
            assert departures == ([(L, 26), (R, 32)] if bits[0] else [(R, 24), (L, 26)])
            assert departures[0] in ancestors(pred, hits[0])
            assert via in ancestors(pred, departures[1])
            assert (via[1] < late[1]) != graph[2]
            assert abs(via[1] - late[1]) == 1 + int(bits[0])
            # Independently compare the positions on K's own receipt count.
            pos = hits[0][1]
            assert sum(v > 0 for v in signed[K][:pos]) == (
                14 - int(graph[2]) if bits[0] else 12
            )
            # The 4228 issue from 4437 changes from after to before the mark.
            mark = next(
                i for i, x in enumerate(w[4437], 1) if x % 8 >= 3 and x >> 3 & bit
            )
            assert signed[4437][mark - 1] == 4646
            assert (signed[4437].index(-R, 2) + 1 < mark) == bits[0]
    return expected


def differential(w, signed, pred, rev):
    """R's two contact intervals differ by two local gaps containing exchanges."""
    gaps = []
    for bit, early, late, returner, issued in [
        (8, 21 if rev else 23, 27, K, 25),
        (16, 47, 51 if rev else 52, 4437, 50),
    ]:
        origin = 4437 if bit == 8 else K
        assert first_direct(R, origin, w, signed, bit)[1] == (R, early)
        assert first_direct(R, returner, w, signed, bit)[1] == (R, late)
        assert early < issued < late and signed[R][issued - 1] == -returner
        assert w[R][issued - 1] >> 3 & bit
        v, j = pred[R, late][-1]
        assert v == returner
        incoming = [
            (i, u)
            for i, u in enumerate(signed[v][: j - 1], 1)
            if u > 0 and w[v][i - 1] >> 3 & bit
        ]
        if bit == 8:
            assert incoming == [(39, R)] and j == 40
        else:
            assert incoming[0] == (23, 4646) and j == 27
            assert set(incoming[1:]) == {(25 + int(rev), R), (26 - int(rev), 4650)}
        [i] = [i for i, u in incoming if u == R]
        assert pred[v, i][-1] == (R, issued)
        gaps.append(sum(v > 0 for v in signed[R][early:late]))
    assert gaps == ([3, 2] if rev else [1, 3])


def extension(raw, bases):
    """Cross-check the clock team's longer experiment including the censored receipt."""
    listener = run_path(str(HERE / "listener.py"))
    late = B["data"](listener["A"]["FILE"], listener["DIGEST"])
    assert len(late) == 4
    for longer, shorter in zip(late, raw[:4], strict=True):
        assert longer[:5] == shorter[:5]
        _, mute, rev, _, _, trials = longer
        _, (links, slots, _), _, _ = bases[int(rev)]
        short = {tuple(arm): B["unpack"](posts) for _, arm, posts in shorter[-1]}
        assert [(n, arm) for n, arm, _ in trials] == list(listener["A"]["settings"]())
        for n, arm, posts in trials:
            w = B["unpack"](posts)
            assert all(w[u].startswith(row) for u, row in short[tuple(arm)].items())
            if mute or arm:
                continue
            signed = {
                u: [-links[u][v % 8] if v % 8 < 3 else slots[u][v % 8 - 3] for v in row]
                for u, row in w.items()
            }
            pred, order = G["P"]["ORIG"]["GRAPH"](signed)
            t, e = first_direct(R, 4437, w, signed, 16)
            differential(w, signed, pred, rev)
            assert t == 18
            assert source_issues(w, signed, pred, order, 16)[pred[e][-1]] == {(4865, 8)}


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert sha256((HERE / "TWIN_RETURN_PLAN.md").read_bytes()).hexdigest() == T["PLAN"]
    raw = B["data"](T["FILE"], DIGEST)
    earlier = G["data"](G["Q"]["FILE"], G["P"]["DIGEST"])
    bases = list(B["preparations"]())
    extension(raw, bases)
    reference = {}
    settings = list(product((474962, 315), (False, True), (False, True)))
    assert len(raw) == len(settings)
    for (placement, mute, rev, sites, pre, trials), key in zip(
        raw, settings, strict=True
    ):
        assert (placement, mute, rev) == key and sites == SITES[placement]
        _, graph, sources0, _ = bases[int(rev)]
        _, _, _, low, common, _ = earlier[2 * int(rev)]
        start = prepare(sites, mute, graph, sources0[None][0], pre, [low, *common])
        vacant = {u for u, v in start.items() if v[0] == 0}
        assert all(start[u][0] == 1 for u in graph[1][K])
        assert [(n, arm) for n, arm, _ in trials] == list(
            T["settings"](placement, mute, vacant)
        )
        if placement == 474962 and not mute:
            _, early = forward(start, graph, vacant, 48)
            influence(graph, vacant, early)
        for n, arm, posts in trials:
            book = B["unpack"](posts)
            assert len(book) == len(posts)
            replay, _ = forward(start, graph, set(arm), n)
            assert replay == book
            k = (rev, tuple(arm))
            if placement == 474962 and not mute:
                prediction = receipts(graph, book, arm)
                if arm == [C]:
                    blank = reference[rev, ()][0][K]
                    assert blank[:38] == book[K][:38]
                    assert blank[38] ^ book[K][38] == 64
                    assert sum(v % 8 < 3 for v in blank[:38]) == 27
                assert reference.setdefault(k, (book, prediction)) == (book, prediction)
            else:
                original, expected = reference[k]
                assert unmarked(original) == unmarked(book)
                for i, s in enumerate((5084, 5088)):
                    if s in sites:
                        bit = 1 << sites.index(s)
                        want = None if mute and bit == 16 else expected[i]
                        assert detector(book[K], graph[1][K], bit)[0] == want
        print(placement, "mute", mute, "reverse", rev, len(trials))
    print("All 64 subsets, 53 excluded seats, both priorities and marker controls.")


if __name__ == "__main__":
    check()
