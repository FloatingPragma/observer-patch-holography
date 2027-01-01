"""Read the paired registrations and the signed books on the same purchases."""

from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PEER = run_path(str(HERE.parent / "check.py"))
CHAIN, P = PEER["CHAIN"], PEER["P"]
N = CHAIN["NEXT"]
F = N["F"]
SUBSETS = ({12, 27, 44}, {0, 46, 50}, {14, 50, 71})
REG = {
    5: ("change", "533533bda332ef0b8a6e973ebb44ea965c536f65ad3f10e88eeb30622cfc3d19"),
    2: ("pair", "8f34c9a43d83fea8f3444c3807a33a150aa5e177c869122e0585793c9942ecc5"),
    3: ("wider", "dfd2d42154066cf8aacd835f43cf461ef13356787eb6506be5085e3aa829ef9c"),
    4: ("four", "4d14de9ad16c94e5f61d075bf8fb37c9e5dccbffd6617d1d815c0829710f8ef7"),
}
PREVIOUS = {
    3: ("stress", "6bb499e1e1188e07bb9b124e8c55cfe2670bcf1a1c5c9b60aea8580bccfd2842"),
    4: ("four", "f48d80b5ad96419ee4bbc27d7bc22683f3887604f99eb60984576e93a4fe702a"),
}


def trials(size, turn=False):
    assert not turn or size == 5
    rows = F["archive"](HERE, *REG[size])
    assert rows.keys() == {
        a + "/" + "-".join(map(str, extras))
        for a in "ABC"
        for extras in combinations(N["BUYERS"], size)
        if size < 5 or any(a <= set(extras) for a in SUBSETS)
    }
    if size == 2:
        for label, w, r, _ in N["records"]():
            k = label.removeprefix("plain/")
            digest, x, y = rows[k]
            assert (
                digest
                == PEER["RAW"]["stress"][k][0]
                == sha256(
                    json.dumps(w, sort_keys=True, separators=(",", ":")).encode()
                ).hexdigest()
            )
            yield k, w, r, {"264": x[4:], "131": y[23:]}
        return
    if size != 5:
        prior = N["read"](*PREVIOUS[size])["digests"]
        assert prior.keys() == rows.keys()
    raw = (N["R"]["LOOPS"] / "source.json.gz").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
    )
    source = json.loads(decompress(raw))
    for k, entry in rows.items():
        pair = entry.pop("front")
        if size != 5:
            assert (
                sha256(json.dumps(entry, sort_keys=True).encode()).hexdigest()
                == prior[k]
            )
        elif turn:
            entry["words"]["264"], pair = entry["turn"]
        _, r = F["disclosed"]("plain/" + k, dict(entry, words={}), source)
        if turn:
            out, receivers = r["roster"]["264"]
            r["roster"]["264"] = [out, receivers[::-1]]
        roster = {int(u): v for u, v in r["roster"].items()}
        w = {
            int(u): N["S"]["answer"](int(u), bytes.fromhex(t), roster)
            for u, t in entry["words"].items()
        }
        yield k, w, r, pair


def arrival(w, r, u, peer, after):
    n = r["start"][str(u)][0]
    for i, (inc, v) in enumerate(w[u]):
        n += inc
        if inc and n > after and v == peer:
            j = i
            while j + 1 < len(w[u]) and w[u][j + 1][0]:
                j += 1
            return n, n + j - i
    raise ValueError("No such receipt")


def inspect(w, r, pair):
    resident = {int(u): z[0] for u, z in r["start"].items() if z[2] == 1}
    assert len(resident) == 162 and resident[131] == 23 and resident[264] == 4
    graph = F["D"]["boundary"](w, resident, {})[0]
    edges = [(a, b) for a, targets in graph.items() for b in sorted(targets)]

    def end(u, i, v):
        (j,) = [j for a, j in graph[u, i] if a == v]
        return j

    _, k = arrival(w, r, 131, 170, 57)
    _, z = arrival(w, r, 264, 215, 14)
    assert end(131, 57, 170) in (44, 45, 46)
    assert k == end(170, 46, 131)
    x = pair["264"][z - 5]
    y = pair["131"][k - 24]
    return edges, k, x >= 57, y >= z


def neighbourhood(r, radius):
    area = {131, 170, 215, 264}
    for _ in range(radius):
        area |= {
            v
            for u in area
            for v in r["roster"][str(u)][0]
            if str(v) in r["start"] and r["start"][str(v)][2] == 1
        }
    return area
