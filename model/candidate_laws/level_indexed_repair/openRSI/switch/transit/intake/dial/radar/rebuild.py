"""Rebuild the three readers' pulse histories from signed payments and native marks."""

from collections import defaultdict, deque
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RELAY = HERE.parent / "returns/peer/relay"
D = run_path(str(RELAY / "trials.py"))
N = D["N"]
MEET = run_path(str(RELAY.parent / "early.py"))["MEET"]
DIGESTS = {
    "pilot3": "000e3f23d53d707e624fd2235f69476ac6b95df1a043dac8df8596132583566a",
    "pilot4": "3283ab43b769f98be2e05f05a1c0a2a0e087508b75551e80624aa8a54f40dca7",
    "third2": "305cd7171cd5bc8a048cf6661b46fb5dfcc0692153dfe1a68bde345cdd34fba8",
    "third3": "c9d56d34efa1706f05eda487f718fbbd1f9cc435404b9b9194ead5f01736acc1",
    "third4": "7d063b1f718a415164c17f28becfec664f91bb1c0566e8c5f1430f99cdd4b0e2",
    "trains": "1cded5b82700c8501faef4fbeebf026b7e794bdb4194552aee1710124a33f1ac",
}


def archive(name):
    return N["F"]["archive"](HERE, name, DIGESTS[name])


def events(size):
    if size == 0:
        rows = archive("trains")
        source_bytes = (N["R"]["LOOPS"] / "source.json.gz").read_bytes()
        assert (
            sha256(source_bytes).hexdigest()
            == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
        )
        source = json.loads(decompress(source_bytes))
        assert rows.keys() == {
            f"{a}/{k}" for a in "ABC" for k in (1, 2, 3, 4, 5, 7, 10, 14)
        }
        for key, record in rows.items():
            entry = record["panel"]
            _, r = N["F"]["disclosed"]("plain/" + key, dict(entry, words={}), source)
            roster = {int(u): v for u, v in r["roster"].items()}
            w = {
                int(u): N["S"]["answer"](int(u), bytes.fromhex(t), roster)
                for u, t in entry["words"].items()
            }
            yield key, w, r, record["marks"]["131"], record["marks"]["135"], None
        return
    records = MEET if size == 2 else archive(f"pilot{size}")
    thirds = archive(f"third{size}")
    assert records.keys() == thirds.keys()
    for k, w, r, relay in D["trials"](size):
        assert r["start"]["131"][0] == 23 and r["start"]["170"][0] == 16
        if size == 2:

            def stream(peer, raw):
                digest, a, b = raw
                assert digest == D["PEER"]["RAW"]["stress"][k][0]
                return {"170": a[16:], peer: b[r["start"][peer][0] :]}

            x = stream("131", records[k])
            y = stream("135", thirds[k])
        else:
            x, y = records[k], thirds[k]
        if size == 2:
            graph = D["F"]["D"]["boundary"](w, {131: 23, 170: 16}, {})[0]
            (stop,) = [j for u, j in graph[131, 54] if u == 170]
            payer = [v for inc, v in w[170] if inc][42 - 17]
            assert stop == (42 if payer == 135 else 43)
        _, h = D["arrival"](w, r, 131, 170, 54)
        _, end = D["arrival"](w, r, 131, 170, 57)
        _, z = D["arrival"](w, r, 264, 215, 14)
        assert (x["170"][44 - 17] >= 57) == (relay["264"][z - 5] >= 57)
        length = 1 + (relay["264"][z - 5] >= 57) + (relay["131"][end - 24] >= z)
        yield k, w, r, x, y, (h, end, length)


def order(w, r, who=(131, 170, 135)):
    inbox = defaultdict(deque)
    ready = deque(w)
    last = {u: (0, 0, 0, 0) for u in w}
    rows = {u: [] for u in who}
    ia, ib, ic = who
    while ready:
        u = ready.popleft()
        i, a, b, c = last[u]
        z = w[u]
        while i < len(z):
            flag, v = z[i]
            if flag:
                arrivals = inbox[v, u]
                if not arrivals:
                    break
                x, y, s = arrivals.popleft()
                if x > a:
                    a = x
                if y > b:
                    b = y
                if s > c:
                    c = s
                if u in rows:
                    if u == ia:
                        a += 1
                    if u == ib:
                        b += 1
                    if u == ic:
                        c += 1
                    rows[u].append((v, a, b, c))
            elif v != r["sink"]:
                arrivals = inbox[u, v]
                if not arrivals:
                    ready.append(v)
                arrivals.append((a, b, c))
            i += 1
        last[u] = (i, a, b, c)
    assert all(last[u][0] == len(w[u]) for u in w) and not any(inbox.values())
    return rows


def screen(key, w, r):
    # Only two training books are needed to eliminate the competing pilots.
    ports = {int(k): v for k, v in r["roster"].items()}
    full = {
        u: D["P"]["READ"]["S"]["answer"](
            u, bytes.fromhex(D["PEER"]["RAW"]["opening"][key[0]].get(str(u), "")), ports
        )
        + z
        for u, z in w.items()
    }
    graph = N["R"]["H"]["graph"](full, r["sink"])
    succ = defaultdict(list)
    for e, earlier in graph.items():
        for z in earlier:
            succ[z].append(e)
    credits = {
        u: [(u, i) for i, (f, _) in enumerate(word) if f] for u, word in full.items()
    }

    def window(n):
        stop = credits[131][n - 1]
        past = D["PEER"]["TEST"]["R"]["reached"](graph, stop)
        future = D["PEER"]["TEST"]["R"]["reached"](succ, stop)
        values = {}
        for u, events in credits.items():
            if u == 131:
                continue
            a = next(
                (i + 1 for i in reversed(range(len(events))) if events[i] in past), None
            )
            b = next((i + 1 for i, item in enumerate(events) if item in future), None)
            if not (a and b):
                continue
            pilot = [full[u][j][1] for _, j in events]
            for v in set(pilot):
                values[u, v] = pilot[:a].count(v) + pilot[:b].count(v)
        return values

    a, b, c = map(window, (24, 28, 29))
    return {
        p
        for p in a.keys() & b.keys() & c.keys()
        if b[p] - a[p] == 4 * (c[p] - b[p]) > 0
    }


def project(size):
    result = {}
    selected = []
    for key, w, r, aa, bb, comparison in events(size):
        s = order(w, r)
        for y, marks in [(131, aa), (135, bb)]:
            for u, v in ((y, 170), (170, y)):
                j = (131, 170, 135).index(v) + 1
                offset = r["start"][str(v)][0]
                assert [max(0, m - offset) for m in marks[str(u)]] == [
                    row[j] for row in s[u]
                ], key
        if size and aa["131"][0] != 16:
            raise AssertionError(key)
        if size:
            # The 2nd, 3rd and 8th B pulses fund the three matched issues.
            a = [i for i, event in enumerate(w[131]) if event == (1, 170)]
            b = [i for i, event in enumerate(w[170]) if event == (1, 135)]
            outgoing = [i for i, event in enumerate(w[170]) if event == (0, 131)]
            assert len(outgoing) == len(a)
            for j, i in ((2, 1), (3, 2), (8, 6)):
                start, end = b[j - 1], outgoing[i - 1]
                assert 1 <= end - start <= 3
                assert all(not inc for inc, _ in w[170][start + 1 : end + 1])
                assert not w[131][a[i - 1] + 1][0]
        if size == 2 and key in ("C/29-71", "C/0-12"):
            selected.append(screen(key, w, r))
        assert key not in result
        result[key] = s, comparison
    if size == 2:
        assert len(selected) == 2
        assert set.intersection(*selected) == {(170, 135)}
    assert len(result) == {0: 24, 2: 198, 3: 660, 4: 1485}[size]
    print(size, len(result), flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates a missing archive.")
    rows = {n: project(n) for n in (2, 3, 4, 0)}
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "pulses.json.gz"
    if sys.argv[1:] and not p.exists():
        with p.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(p.read_bytes()) == raw
    print(len(raw), sha256(raw).hexdigest())
