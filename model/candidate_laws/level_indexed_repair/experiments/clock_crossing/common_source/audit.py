"""Audit the archived issues and receipts, including every individual trip."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
SHA = {
    63427: "8ad3ca338119905980edffee6786a91ab0d84b1aea5fdae070e32480d0929b33",
    63428: "e0f33c741b8077c4b293136b87ef1cd69488b05fecafc9767d6d62c016f2e4bf",
    63429: "698a54d1c89a02946484b33733eddd4f9a42d9969f8b0d9274db01fcbace6663",
}
CODE = bytes(i % 8 for i in range(256))
DROP = [bytes(i for i in range(256) if i % 8 != k) for k in range(6)]
LABELS = bytes(i >> 3 for i in range(256))


def load(seed):
    raw = decompress((HERE / f"{seed}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA[seed]
    data = json.loads(raw)
    assert data["law"] == "level_indexed_repair/0.1"
    assert data["options"] == dict(level=0, seed=seed, stock=4,
                                  placement=1, reverse_priority=(seed == 63429))
    assert len(data["names"]) == len(set(map(tuple, data["names"]))) == 38
    assert len(data["graph"]) == len(data["intake"]) == 38
    return data


def tape(trial):
    return [bytes.fromhex(w) for w in trial["tape"]]


def match(data, words, opening=None, source=None, count=0, deposits=None):
    """Check links, cyclic hands, funding, closed turns and all carried bits."""
    graph, intake, sink = data["graph"], data["intake"], data["sink"]
    assert len(words) == 38
    for u, word in enumerate(words):
        row = graph[u]
        assert sorted(v for v in intake[u] if v >= 0) == sorted(v for v in row if v != sink)
        codes = word.translate(CODE)
        assert not codes or max(codes) < 6
        issues = codes.translate(None, b"\x03\x04\x05")
        assert issues
        if opening is None:
            extra = 3 if deposits is None else deposits.get(u, 0)
        else:
            extra = count if u == source else 0
            assert len(issues) % 3 == 0
            prior = opening[u].translate(CODE).translate(None, b"\x03\x04\x05")
            assert issues[0] == (prior[-1]+1) % 3
        assert 2*len(issues) == len(word)+extra
        order = bytes((issues[0]+k) % 3 for k in range(3))
        assert issues == (order*(len(issues)//3+1))[:len(issues)]
        for door, v in enumerate(row):
            if v == sink:
                continue
            assert (u-v) % 2 and row.count(v) == 1 and graph[v].count(u) == 1
            index = intake[v].index(u)
            sent = word.translate(LABELS, DROP[door])
            taken = words[v].translate(LABELS, DROP[3+index])
            assert sent == taken


def trace(data, words, source, count):
    """Follow one funded issue until collection, with no simulator service dates."""
    graph, intake = data["graph"], data["intake"]
    pos = [0]*len(words)
    for _ in range(count):
        u = source
        while True:
            x = words[u][pos[u]]
            pos[u] += 1
            assert x % 8 < 3
            v = graph[u][x % 8]
            if v == data["sink"]:
                break
            y = words[v][pos[v]]
            pos[v] += 1
            assert y % 8 == 3+intake[v].index(u) and x//8 == y//8
            u = v
    assert pos == list(map(len, words))


def audit(data):
    opening = [bytes.fromhex(w) for w in data["opening"]]
    match(data, opening)
    calibration = data["options"]["seed"] == 63427
    if calibration:
        expected = [(s, 6480, True) for s in (0, 3, 4, 9, 12, 21, 22, 24, 32)]
    else:
        expected = [(6, 19440, b) for b in (False, True)]
    for trial, (s, n, bulk) in zip(data["trials"], expected, strict=True):
        assert (trial["source"], trial["count"], trial["bulk"]) == (s, n, bulk)
        words = tape(trial)
        match(data, words, opening, s, n)
        if not bulk:
            trace(data, words, s, n)


def local(data, trial, c):
    # Recode the intake slot as the door with the same neighbour.
    roster = data["graph"][c]
    table = [0, 1, 2]+[3+roster.index(u) for u in data["intake"][c]]
    return bytes(table[x % 8] for x in bytes.fromhex(trial["tape"][c]))
