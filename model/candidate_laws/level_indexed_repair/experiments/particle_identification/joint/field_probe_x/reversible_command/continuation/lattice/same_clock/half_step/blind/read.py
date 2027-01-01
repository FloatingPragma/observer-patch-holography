"""Score the individual named records, then check all bilateral payments independently."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "strict.py"))
R, LAB = T["R"], T["LAB"]
N, W, P, Z = LAB["CREW"]
SETTINGS = ("original", "1", "2", "3", "4", "probe")
DIGEST = "fc92c3feca4505a077c02fc77fea154ee94eca1f3fc794c0060ffa3edcb7c7d3"


def load():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    assert set(data) == set(T["MOUNTS"]) == {"5/1", "6/-1"}
    return data


def read_n(w, setting, probe, short):
    """Only N's local word, the announced instrument and its fixed codebooks."""
    # The W commissioning receipt counts as the first receipt in w.
    prefix = T["prefix"]
    extra = 3 if setting == "probe" else 0
    after_w = w[len(prefix(w, 1)) :]
    end = probe[prefix(after_w, 31 + extra)[-4:]]
    if setting == "probe":
        middle = probe[prefix(after_w, 17)[-4:]]
    elif setting == "original":
        middle = R["reading"](short[prefix(after_w, 7)])
    elif setting == "4":
        slot = prefix(after_w, 12)[-1] - 3
        sender = T["CHART"][1][slot]
        middle = {Z: (1, 0), P: (1, 2)}[sender]
    else:
        middle = None
    return middle, end


def compare(arms, setting, probe, short):
    assert set(arms) == {"P", "Z"}
    local = []
    for d, expected in [("P", (1, 0)), ("Z", (1, 2))]:
        words = {int(u): bytes.fromhex(t) for u, t in arms[d]["words"].items()}
        assert len(words) == 10
        middle, end = read_n(words[N], setting, probe, short)
        assert end == (2, 2)
        assert middle == (expected if setting in ("probe", "original", "4") else None)
        local.append(words)
    diff = {u for u in local[0] if local[0][u] != local[1][u]}
    if setting in ("1", "2", "3", "4"):
        assert diff == [set(), {Z}, {P, Z}, {N, P, Z}][int(setting) - 1]
    if setting == "2":
        a, b = (v[Z] for v in local)
        assert a[:25] == b[:25] and a[27:] == b[27:]
        assert a[25:27] == b[25:27][::-1]
        assert a[25] < 3 <= a[26] and sum(c >= 3 for c in a[:27]) == 13
        door, slot = T["MOUNTS"]["5/1"]["chart"][str(Z)]
        assert door[a[25]] == 33358338 and slot[a[26] - 3] == N
    if setting == "4":
        a, b = (w[N] for w in local)
        assert a[:45] == b[:45] and (a[45], b[45]) == (4, 5)
    return diff


def audit(lab, trial, d, setting):
    """Replay funds and the unique permitted worker against each native ticket."""
    state = {int(u): v.copy() for u, v in lab["preparation"]["start"].items()}
    chart = {int(u): v for u, v in lab["chart"].items()}
    clocks = {u: [0, 0] for u in state}
    books = {u: bytearray() for u in state}
    grants = {u: [] for u in state}

    def match(ticket):
        u, v, k, i, debit, credit = ticket
        for x, j, n in ((u, 0, debit), (v, 1, credit)):
            if x in clocks:
                clocks[x][j] += 1
                assert clocks[x][j] == n

    for op, ticket in lab["flight"]["preparation"]:
        if op == "turn":
            match(ticket)
    for ticket in lab["flight"]["tickets"][:7]:
        match(ticket)
    for op, ticket in lab["preparation"]["prep"]:
        if op == "turn":
            match(ticket)
    assert trial["offsets"] == {str(u): v for u, v in clocks.items()}
    ledger = iter(trial["tickets"])

    def spend(c):
        u = LAB["LOCAL"][c]
        grants[u].append(len(books[u]))
        state[u][0] += 1
        while u in LAB["CREW"]:
            ticket = next(ledger)
            match(ticket)
            payer, v, k, i, _, _ = ticket
            assert payer == u and state[u] == [2, k]
            assert 0 <= k < 3 and chart[u][0][k] == v
            assert 3 <= i < 6 and chart[v][1][i - 3] == u
            books[u].append(k)
            books[v].append(i)
            state[u] = [1, (k + 1) % 3]
            state[v][0] += 1
            u = v
        assert all(state[v][0] == 1 for v in LAB["CREW"])

    def span(g, n, expected):
        before = clocks[N][1]
        for c in g:
            spend(c)
        assert clocks[N][1] - before == n
        offsets = LAB["offsets"](
            {str(u): v for u, v in state.items()}, lab["preparation"]["start"]
        )
        assert offsets == R["BY_READING"][expected]

    e = "Z" if d == "P" else "P"
    first = d + "N" * 6 + e + "N" * 6 + e + "N" * 13
    last = d + "N" * 21 + "W" * 6
    if setting != "original":
        j = 1 if setting == "probe" else int(setting)
        # Relocate N grants. Keep each command's multiset and selected order.
        moved = list("N" * 28)
        moved[1], moved[2], moved[-j - 1] = d, e, e
        assert sorted(moved) == sorted(first)
        first = moved
    mid = (1, 0) if d == "P" else (1, 2)
    span("W", 1, (1, 1))
    span(first, 14, mid)
    if setting == "probe":
        span("N" * 6, 3, mid)
    span(last, 14, (2, 2))
    span("N" * 6, 3, (2, 2))
    assert next(ledger, None) is None
    assert trial["end"] == {str(u): v for u, v in state.items()}
    assert trial["words"] == {str(u): v.hex() for u, v in books.items()}
    return grants


def check():
    data = load()
    probe, short = T["probe"](), R["table"]()
    results = {}
    for mount, settings in data.items():
        assert set(settings) == set(SETTINGS)
        for name in SETTINGS:
            diff = compare(settings[name], name, probe, short)
            assert results.setdefault(name, diff) == diff
    for mount, settings in data.items():
        count = 0
        for name, arms in settings.items():
            positions = []
            for d, trial in arms.items():
                positions.append(audit(T["MOUNTS"][mount], trial, d, name))
                count += len(trial["tickets"])
            if name == "1":
                assert positions[0] == positions[1]
                a, b = (arms[d]["tickets"] for d in "PZ")
                changed = [
                    i + 1 for i, (x, y) in enumerate(zip(a, b, strict=True)) if x != y
                ]
                assert changed == [10, 11, 82, 85]
                for first, last in ((10, 11), (82, 85)):
                    assert a[first - 1] == b[last - 1] and a[last - 1] == b[first - 1]
                    touched = [set(t[:2]) for t in a[first - 1 : last]]
                    assert all(not touched[0].intersection(t) for t in touched[1:])
                    assert all(not touched[-1].intersection(t) for t in touched[:-1])
                assert sorted(arms["P"]["tickets"]) == sorted(arms["Z"]["tickets"])
            assert arms["P"]["end"] == arms["Z"]["end"]
        print(mount, count, "payments")
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
