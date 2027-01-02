"""Check the first receipt prediction and two indistinguishable stopping cases."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ACQ = run_path(str(HERE / "acquire_labels.py"))
LOCAL = ACQ["LOCAL"]
DIGEST = "d9e7f5da38922afa9bf877342da895092f1f60b7d06ec0a0e83d5d9cec9771bd"
A, B = 5357, 5521


def decode(raw, source, labels, links, hands, sink):
    """Check each recorded side. One live payment accumulates every visited label."""
    path, bits, u = [], 0, source
    stream = iter(raw)
    while u != sink:
        path.append(u)
        bits |= labels.get(u, 0)
        door = hands[u]
        assert next(stream) == 8 * bits + door
        hands[u] = (door + 1) % 3
        v = links[u][door]
        if v != sink:
            assert next(stream) == 8 * bits + 3 + sorted(links[v]).index(u)
        u = v
    assert next(stream, None) is None
    return path


def stops(path):
    return [LOCAL["positions"](path, u) for u in (A, B)]


def cannot_predict_stopping(paths):
    """Lane zero only, at most one label per base face, unchanged contacts."""
    required = {5416, 5450, 5456, 5460, 5486, 5494, 5496, 5498}
    for yes, no in ((5550, 5545), (5573, 5410)):
        signatures = []
        for s in (yes, no):
            p = paths[s]
            i, j = stops(p)
            assert s not in (A, B) and (len(i) >= 4) == (len(j) >= 4) == (s == yes)
            assert j[0] < i[0] and i[2] < j[2]
            past = p[:max(i[2], j[2]) + 1]
            assert not {0, 7}.intersection(past)
            if yes == 5550:
                assert {u // 512 for u in past} == {10}
            else:
                assert {u // 512 for u in past} == {10, 11}
                assert not required.intersection(past)
            # At every local receipt the payload contains exactly the labels
            # encountered before it. Every issue here follows its receipt.
            signatures.append([{v for v in p[:k] if v % 2 == 0} for k in i[:3] + j[:3]])
        differing = set().union(*(x ^ y for x, y in zip(*signatures, strict=True)))
        assert differing == (required if yes == 5550 else {5438})


def check():
    raw = decompress((HERE / "labels.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    _, sink, _, header, records = ACQ["originals"]()
    links = {u: (p, q, r) for u, p, q, r, _ in header}
    hand = {u: i for u, _, _, _, i in header}
    assert links[5616][hand[5616]] == B and links[5358][hand[5358]] == 5355
    paths = {s: LOCAL["chain"]({u: bytes.fromhex(w) for u, w in book}, s, links, hand, sink)
             for s, book in records}
    cannot_predict_stopping(paths)
    expected = [(3431, 5616, False), (340, 5358, False), (3431, 5616, True)]
    results = []
    for (placement, sites, pre, panel), (place, fifth, warm) in zip(json.loads(raw), expected, strict=True):
        assert placement == place and sites[-1] == fifth and bool(pre) == warm
        assert [s for s, _ in panel] == list(paths)
        labels = {u: 1 << k for k, u in enumerate(sites)}
        after = hand.copy()
        if warm:
            route = decode(bytes.fromhex(pre), 5470, labels, links, after, sink)
            assert len(route) == 20 and not set(route).intersection(labels)
            assert not set(route).intersection(LOCAL["region"](links, A, B, 2))
            assert all(set(route).intersection(p) for p in paths.values())
        counts = Counter()
        for source, words in panel:
            data = bytes.fromhex(words)
            path = decode(data, source, labels, links, after.copy(), sink)
            i, j = stops(path)
            assert tuple(tuple(path[k - 1] for k in row[:3]) for row in (i, j)) == LOCAL["ACQ"]["PREFIX"]
            # The only detector input is the high bit of the first receipt.
            at = i[0] if fifth == 5616 else j[0]
            seen = bool(data[2 * at - 1] & 128)
            predict_a = not seen if fifth == 5616 else seen
            assert predict_a == (i[0] < j[0]) != (i[2] < j[2])
            assert (len(i) > 3) == (len(j) > 3)
            if len(i) > 3:
                assert max(i[2], j[2]) < min(i[3], j[3])
                assert predict_a == (i[3] < j[3])
            counts[predict_a, len(i) > 3] += 1
            base = paths[source]
            if warm:
                assert len(base) != len(path)
                assert [v for v in base if v in (A, B)] == [v for v in path if v in (A, B)]
                if len(i) > 3:
                    x, y = stops(base)
                    assert base[min(x[0], y[0]):max(x[-1], y[-1])] != path[min(i[0], j[0]):max(i[-1], j[-1])]
            else:
                assert base == path
        results.append(counts)
    assert results[0] == results[1] == results[2]
    return results[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("A first, fourth present", check())
