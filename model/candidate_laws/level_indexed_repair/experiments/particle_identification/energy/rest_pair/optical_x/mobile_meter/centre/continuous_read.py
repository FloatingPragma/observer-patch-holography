"""Two continuous receiver words suffice on the independently restricted input menu."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "read.py"))
S = run_path(str(HERE / "sequence.py"))
R = S["R"]
P, Y, N = S["P"], S["Y"], R["G"]["GUIDE"][7]
WORK, READERS, EDGES = (R[k] for k in ("WORK", "READERS", "EDGES"))
GAIN = ((41, 91, 32, 232, 55, 110, 23, 43, 14, 19),
        (19, 14, 43, 23, 110, 55, 232, 32, 91, 41))


def income(i, raw, *, reserve_grants=False):
    """No other receiver, reference copy, door, exposure type or launch label."""
    v, source, tag = READERS[i]
    h = dict(zip(WORK, GAIN[i], strict=True))
    h[v] = 495
    assert all(3 * h[u] == sum(h.get(w, 0) for w in EDGES[u]) for u in WORK)
    signal, marker = (bytes([R["SLOT"](u, v)]) for u in (source, tag))
    marks = bytes.fromhex(raw).split(marker)
    assert len(marks) == 772 and marks[-1] == b""
    assert all(hit in (b"", signal) for hit in marks[:386])
    assert marks[386] == signal * len(marks[386])

    def terminal(window):
        x = BASE["read"](i, (marker.join(window) + marker).hex())
        return sum(h[u] - h.get(w, 0) for u in WORK
                   for w in EDGES[u][:x // BASE["C"]["UNITS"][u] % 3])

    delta = terminal(marks[387:-1]) - terminal(marks[2:386])
    hits = sum(map(len, marks[386:-1]))
    known_inputs = 384 * h[R["FAR"]]
    if reserve_grants:
        known_inputs += sum(h[u] for u in WORK)
    return 495 * hits + delta - known_inputs


def solve(a, b):
    p, e = divmod(91*b - 14*a, 1155)
    y, f = divmod(19*a - 41*b, 1155)
    assert not e and not f
    return p, y


def bilateral(case, anchor, width, spec, *, reserve_grants=False, withdraw=()):
    """Audit the paid experiment separately from the receiver-only decoder."""
    assert case["start"] == anchor["start"] and case["prep"] == anchor["prep"]
    hand = {int(u): j for u, (_, j) in case["start"].items()}
    pages = {}
    counts = Counter()

    def ticket(u, v, out, inc):
        pages.setdefault(str(u), bytearray()).append(out)
        pages.setdefault(str(v), bytearray()).append(inc)
        counts[u, 0] += 1
        counts[v, 1] += 1

    def send(u):
        j = hand[u]
        hand[u] = (j + 1) % 3
        v = EDGES[u][j]
        ticket(u, v, j, R["inlet"](u, v, width))
        return v

    def mark():
        for u in R["PROBES"]:
            for _ in range(3):
                send(u)

    def question():
        u = R["FAR"]
        while u in WORK:
            u = send(u)
        mark()

    for _ in range(386):
        question()
    stop, retire, extras = spec
    assert len(case["path"]) == stop
    for actual, ref in zip(case["path"], anchor["path"][:stop], strict=True):
        u, v, out, inc, debit, credit = ref
        assert actual == [u, v, out, inc, debit + counts[u, 0], credit + counts[v, 1]]
        if u in WORK:
            assert hand[u] == out
            hand[u] = (out + 1) % 3
    for u, v, out, inc, *_ in case["path"]:
        ticket(u, v, out, inc)
    extra = Counter(extras)
    if not retire:
        extra[case["path"][-1][1]] += 1
    extra.subtract(withdraw)
    assert set(extra) <= set(WORK)
    if reserve_grants:
        assert case["before_fill"] == {str(u): 1 + extra[u] for u in WORK}
        extra.update(WORK)
    assert all(count >= 0 for count in extra.values())
    while extra.total():
        for u in WORK:
            while extra[u]:
                extra[u] -= 1
                v = send(u)
                if v in WORK:
                    extra[v] += 1
    mark()
    for _ in range(384):
        question()
    assert {u: w.hex() for u, w in pages.items()} == case["pages"]


def check():
    data = R["M"]["load"](HERE / "continuous.json.gz")
    anchors = R["M"]["load"](HERE / "books.json.gz")
    assert set(data) == set(anchors) == {f"{s}/{w}" for s in (-1, 1) for w in (5, 6, 7)}
    expected = {"empty": (0, 0), "at P": (1, 0), "at Y": (1, 0), "onward": (1, 0),
                "remove P": (0, 0), "remove Y": (1, -1), "replace Y": (1, 0),
                "217": (217, 0), "577": (1, 576), "mixture": (23, 17),
                "three": (3, 0), "other": (3, 0)}
    for key, row in data.items():
        anchor = anchors[key]
        assert row["source"] == anchor["source"]
        trials = row["trials"]
        assert set(trials) == set(expected) == set(S["CASES"])
        for name, case in trials.items():
            a, b = [income(i, case["pages"][str(v)]) for i, (v, _, _) in enumerate(READERS)]
            assert solve(a, b) == expected[name]
            bilateral(case, anchor, int(key[-1]), S["CASES"][name])
        for v, _, tag in READERS:
            words = {k: bytes.fromhex(t["pages"][str(v)]) for k, t in trials.items()}
            assert words["three"] == words["other"]
            assert words["at Y"] == words["replace Y"] == words["at P"] == words["onward"]
            assert words["217"] != words["577"]
            marker = bytes([R["SLOT"](tag, v)])
            assert words["217"].split(marker)[387:] == words["577"].split(marker)[387:]
        n_words = [bytes.fromhex(trials[t]["pages"][str(N)]) for t in ("three", "other")]
        assert len(n_words[0]) == len(n_words[1]) + 1
        assert n_words[0] == n_words[1] + bytes([R["SLOT"](P, N)])
    return len(data) * len(expected)


if __name__ == "__main__":
    assert __debug__
    print(check(), "continuous two-receiver trials")
