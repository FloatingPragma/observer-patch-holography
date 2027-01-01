"""Reconstruct the two pulse trains from signed books. Use --rebuild to check all records."""

from collections import Counter, defaultdict, deque
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CHECK = run_path(str(HERE / "check.py"))
REPLAY = run_path(str(HERE / "rebuild.py"))
N = REPLAY["N"]
DIGESTS = {
    "dispatch": (
        "fa77b94a9970c21987b3b46029ffa878c70d360bfa2489399d973e2f2a3a7e96",
        216,
    ),
    "watches": (
        "3456d8040a8c25975dd99fc3d50505c53dfa22455be30b8273e46435b6091e62",
        277,
    ),
    "longer": ("eef24a1e51dc5d8bd3f04e063aae75409d4b4f64d15187d2d5f0d36ea39440f8", 48),
    "final": ("0a8f7ef99841ca79c7477570b8cad85a031bc972148c0428fe0902ab0afe7767", 72),
    "paired": ("577a533323338a34bb5aba87e9f311a22bc2c30d6dba6fd9ef7a415ce54c9929", 72),
}
READERS = (77, 106, 50, 71)
BUYERS = N["BUYERS"]


def trace(w, sink, readers=READERS):
    """Transport post-cut signed prefix lengths by exact issue ordinal."""
    inbox = defaultdict(deque)
    ready = deque(w)
    state = {u: [0] * len(readers) for u in w}
    place = dict.fromkeys(w, 0)
    pos = {u: i for i, u in enumerate(readers)}
    a, b, sends = [], [], []
    while ready:
        u = ready.popleft()
        i = place[u]
        x = state[u]
        while i < len(w[u]):
            inc, v = w[u][i]
            if inc:
                queue = inbox[v, u]
                if not queue:
                    break
                y = queue.popleft()
                for j, m in enumerate(y):
                    if m > x[j]:
                        x[j] = m
                if u == 131 and v == 170:
                    a.append(tuple(x))
                if u == 170 and v == 135:
                    b.append(tuple(x))
            else:
                if u == 170 and v == 131:
                    sends.append(len(b))
                if v != sink:
                    if u in pos:
                        x[pos[u]] = i + 1
                    queue = inbox[u, v]
                    if not queue:
                        ready.append(v)
                    queue.append(tuple(x))
            i += 1
        place[u] = i
    assert all(place[u] == len(w[u]) for u in w) and not any(inbox.values())
    return a, b, sends


def archive(name, digest):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def panels(name):
    raw = (N["R"]["LOOPS"] / "source.json.gz").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
    )
    source = json.loads(decompress(raw))
    digest, total = DIGESTS[name]
    cases = archive(name, digest)
    assert len(cases) == total
    for key, row in cases.items():
        mode = key.split("/")[1].split("-")[0]
        panel = row["panel"]
        _, r = N["F"]["disclosed"]("plain/" + key, dict(panel, words={}), source)
        if mode.startswith(("reverse", "turn")):
            u = key.split("-")[1] if mode == "reverse" else mode[4:]
            out, prior = r["roster"][u]
            r["roster"][u] = [out, prior[::-1]]
        ports = {int(u): v for u, v in r["roster"].items()}
        w = {
            int(u): N["S"]["answer"](int(u), bytes.fromhex(t), ports)
            for u, t in panel["words"].items()
        }
        assert [r["start"][str(u)][0] for u in (131, 170, 77, 106)] == [23, 16, 44, 25]
        yield key, w, r, row["marks"]


def projection(w, r, marks=None, known=None):
    a, b, sends = trace(w, r["sink"])
    if known is None:
        s = {str(u): rows for u, rows in REPLAY["order"](w, r).items()}
    else:
        s = known
    low, high = CHECK["brackets"](s, 0, 1)
    assert len(sends) == len(a) and sends == [j or 0 for j in low]
    if marks:
        for label, pair in marks.items():
            if label in ("131", "135"):
                order = s
                who = (131, 170, 135)
            else:
                left, right = (106, 77) if label in ("77", "106") else (50, 71)
                who = (131, left, right) if str(left) == label else (170, left, right)
                order = {str(u): v for u, v in REPLAY["order"](w, r, who).items()}
            for u, v in (tuple(pair), tuple(pair)[::-1]):
                base = r["start"][v][0]
                j = who.index(int(v)) + 1
                assert [max(0, i - base) for i in pair[u]] == [e[j] for e in order[u]]
    return a, b, low, high


def reports(key, w, r, marks, row):
    """At 170's 58th credit, the next issue can still precede B17."""
    a, b, lows, _ = row
    trigger = [v for inc, v in w[170] if inc][40:42] == [131, 215]
    target = len(a) >= 14 and len(b) >= 17 and lows[11] == 15 and lows[13] == 16
    if target:
        first = [i for i, e in enumerate(w[170]) if e == (0, 131)]
        arrivals = [i for i, e in enumerate(w[170]) if e[0]]
        assert arrivals[41] < first[13] < arrivals[42]
        assert [
            i for i, p in enumerate([v for inc, v in w[131] if inc], 24) if p == 170
        ][11:14:2] == [65, 73]
        assert [
            i for i, p in enumerate([v for inc, v in w[170] if inc], 17) if p == 135
        ][14:17:2] == [52, 59]
        assert [marks["131"]["131"][i - 24] for i in (65, 73)] == [52, 58]
        if "106" in marks:
            assert marks["106"]["131"][73 - 24] == 76
            assert marks["77"]["170"][59 - 17] == 117
    return trigger, target


def rebuild():
    data = {}
    for name in DIGESTS:
        rows = {}
        for key, w, r, marks in panels(name):
            row = projection(w, r, marks)
            if name in ("dispatch", "watches"):
                row = (*row, *reports(key, w, r, marks, row))
            rows[key] = row
        data[name] = rows
        print(name, len(rows), flush=True)
    data["five"] = {k: projection(w, r) for k, w, r, _ in REPLAY["D"]["trials"](5)}
    print("five", len(data["five"]), flush=True)
    raw = archive("pulses", CHECK["DIGEST"])
    for n in (0, 2, 3, 4):
        rows = raw[str(n)]
        data[str(n)] = {
            k: projection(w, r, known=rows[k][0]) for k, w, r, *_ in REPLAY["events"](n)
        }
        assert rows.keys() == data[str(n)].keys()
        print(n, len(rows), flush=True)
    body = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "compared.json.gz"
    if not path.exists():
        with path.open("xb") as f:
            f.write(compress(body, mtime=0))
    assert decompress(path.read_bytes()) == body
    print(len(body), sha256(body).hexdigest(), flush=True)


SUMMARY = "88b80433f13e6611850e16483a3778e2e8cf3989a9743e1500f12b10839faea9"


def differences(w, i, j):
    """Whose post-cut signed histories distinguish A_i and B_j?"""
    sends = defaultdict(list)
    receipts = defaultdict(list)
    for u, word in w.items():
        for place, (incoming, v) in enumerate(word):
            (receipts if incoming else sends)[u, v].append(place)
    edges = {
        (u, end): (v, start)
        for (u, v), stops in receipts.items()
        for end, start in zip(stops, sends[v, u], strict=True)
    }

    def past(home, payer, index):
        reached = {}
        stack = [(home, receipts[home, payer][index - 1])]
        while stack:
            u, last = stack.pop()
            old = reached.get(u, -1)
            if last <= old:
                continue
            reached[u] = last
            for pos in range(old + 1, last + 1):
                if (u, pos) in edges:
                    stack.append(edges[u, pos])
        return reached

    a = past(131, 170, i)
    b = past(170, 135, j)
    return {u for u in a.keys() | b.keys() if a.get(u) != b.get(u)} - {131, 170}


def minimal():
    changes = []
    for key, w, _, _ in panels("final"):
        if key == "A/long6-71":
            changes.append(differences(w, 28, 33))
        if key == "A/long8-0":
            changes.extend((differences(w, 15, 19), differences(w, 31, 37)))
        if len(changes) == 3:
            break
    assert len(changes) == 3 and {71, 96, 100, 135} in changes
    assert not set.intersection(*changes)
    assert all(d & {50, 71} for d in changes)


def minimum(row, p, q, origin, k, h=0):
    a, b, low, high = row[:4]

    def price(t):
        return k * sum(t[:2]) + h * sum(t[2:])

    x = [price(t) + p * i + origin for i, t in enumerate(a)]
    y = [price(t) + q * j for j, t in enumerate(b, 1)]
    return min(
        [j - i for z in (x, y) for i, j in zip(z, z[1:])]
        + [t - y[j - 1] for t, j in zip(x, low) if j]
        + [y[j - 1] - t for t, j in zip(x, high) if j]
    )


def tie(row, i, j, earlier, count=4):
    a, b, low, high = row[:4]
    assert a[i - 1][:count] == b[j - 1][:count]
    assert (low if earlier == "B" else high)[i - 1] == j


def reverse_sign(row):
    """Allow a different pulse ratio on the target. Preserve every marked order."""
    a, b, low, high = row[:4]
    assert len(a) == 14 and len(b) == 17
    assert high[10] <= 15 and high[11] == 16 and high[12] == 17
    assert low[12:] == [16, 16]
    assert minimum(row, 198, 200, 900, 1000, 1000) > 0
    # Place issue 12 just after B15 and 14 just before B17.
    for index, j, shift, flight in ((12, 15, 1, 77), (14, 17, -1, 75)):
        end = 1000 * sum(a[index - 1]) + 198 * (index - 1) + 900
        start = 1000 * sum(b[j - 1]) + 200 * j + shift
        assert end - start == flight


def setting(group, key):
    """Count preparations by opening, funding vector and reversed priority."""
    tag, mode = key.split("/")
    grants = Counter()
    turn = None
    if group in ("2", "3", "4", "five"):
        grants.update(map(int, mode.split("-")))
    elif group == "0":
        grants.update(dict.fromkeys(BUYERS, int(mode)))
    elif group in ("longer", "final", "paired"):
        label, *rest = mode.split("-")
        grants.update(
            dict.fromkeys(
                BUYERS, int(label.removeprefix("paired").removeprefix("long"))
            )
        )
        grants.update(map(int, rest))
    else:
        grants.update((14, 29, 31, 50))
        if mode.startswith(("load", "turn")):
            action, mode = mode.split("-", 1)
            if action.startswith("turn"):
                turn = int(action[4:])
            else:
                grants[int(action[4:])] += 1
        verb, *args = mode.split("-")
        if verb == "reverse":
            turn = int(args[0])
        elif verb == "add":
            grants[int(args[0])] += 1
        elif verb in ("move", "cross"):
            grants[int(args[0])] -= 1
            grants[int(args[1])] += 1
        else:
            assert verb == "base"
    return tag, turn, tuple(sorted((k, v) for k, v in grants.items() if v))


def distinct(rows):
    seen = {}
    targets = set()
    for group in ("0", "2", "3", "4", "five", *DIGESTS):
        repeated = 0
        for key, row in rows[group].items():
            prep = setting(group, key)
            repeated += int(prep in seen)
            assert seen.setdefault(prep, row[:4]) == row[:4]
            if len(row) > 4 and row[5]:
                targets.add(prep)
        assert repeated == {"dispatch": 3, "watches": 113}.get(group, 0)
    assert len(seen) == 3257 and len(targets) == 64


def endpoints(row):
    """Each limiting clock admits weak order when the offset may vary."""
    a, b, low, _ = row[:4]
    for p, q in ((8, 7), (7, 6)):
        origin = max(
            1000 * (sum(b[j - 1]) - sum(a[i])) + q * j - p * i
            for i, j in enumerate(low)
            if j
        )
        assert minimum(row, p, q, origin, 1000, 1000) >= 0


def stages(rows):
    """Retain the forecasts, including each failed transfer."""
    old = Counter()
    first = Counter()
    second = Counter()
    examples = []
    for group, records in rows.items():
        for key, row in records.items():
            endpoints(row)
            lower = row[2]
            delta = int(lower[9] >= 13)
            if group in ("0", "2", "3", "4", "dispatch", "watches"):
                old[group] += minimum(row, 7, 6, 15, 2) > 0
            if group in ("five", "longer"):
                first[group] += minimum(row, 30, 26, 67 + 2 * delta, 8) > 0
            if group == "final":
                second[group] += minimum(row, 46, 40, 105 + 2 * delta, 12) > 0
            if group in ("dispatch", "watches"):
                trigger, target = row[4:]
                assert (trigger != target) == key.endswith("/reverse-170")
                if target:
                    a, b, low, _ = row[:4]
                    assert low[11] == 15 and low[13] == 16 and len(b) >= 17
                    assert a[11] == b[14] and a[13] == b[16]
                    assert row[3][9] <= 14
                    reverse_sign(row)
                    if group == "dispatch" or key.split("/")[1].startswith(
                        ("base", "cross", "turn")
                    ):
                        examples.append(key)
            assert minimum(row, 46, 40, 105 + 2 * delta, 12, 30) > 0, (group, key)
    print(old, first, second, len(examples), flush=True)
    assert old == {
        "2": 198,
        "3": 660,
        "4": 1485,
        "0": 4,
        "dispatch": 216,
        "watches": 277,
    }
    assert first == {"five": 321, "longer": 44}
    assert second == {"final": 50}
    assert len(examples) == len(set(examples)) == 64
    assert sum(k.split("/")[1].startswith(("move", "add")) for k in examples) == 14
    assert sum(k.split("/")[1].startswith("cross") for k in examples) == 1
    assert sum(k.split("/")[1].startswith("turn") for k in examples) == 34


def check():
    rows = archive("compared", SUMMARY)
    assert {k: len(v) for k, v in rows.items()} == {
        "0": 24,
        "2": 198,
        "3": 660,
        "4": 1485,
        "five": 321,
        **{k: n for k, (_, n) in DIGESTS.items()},
    }
    for key in ("A/5", "B/7", "C/5"):
        tie(rows["0"][key], 10, 13, "A")
        tie(rows["0"][key], 17, 21, "B")
    # Disjoint slope constraints for 77 and 106 alone.
    tie(rows["final"]["A/long6-71"], 17, 21, "B", 2)
    tie(rows["final"]["A/long6-71"], 28, 33, "A", 2)
    tie(rows["final"]["A/long8-0"], 15, 19, "B", 2)
    tie(rows["final"]["A/long8-0"], 31, 37, "A", 2)
    for key, row in rows["watches"].items():
        if key in rows["dispatch"]:
            assert row == rows["dispatch"][key]
        if key.endswith("/base"):
            assert row[:4] == rows["4"][key[0] + "/14-29-31-50"]
    assert len(rows["watches"].keys() & rows["dispatch"].keys()) == 14
    distinct(rows)
    tie(rows["0"]["B/7"], 23, 28, "A")
    stages(rows)
    minimal()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--rebuild"]):
        raise SystemExit("Enable assertions. Use --rebuild for the signed histories.")
    if sys.argv[1:]:
        rebuild()
    check()
