"""Read the work and clock gates only from the matched native payments."""

from collections import Counter
import gzip
import json
from pathlib import Path
from itertools import pairwise

HERE = Path(__file__).resolve().parent
A, B, C = 1582, 3432, 3621


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def local(walk, u):
    page = []
    for payer, receiver, out, incoming, issue, receipt in walk:
        if payer == u:
            page.append((receiver, out, issue))
        if receiver == u:
            page.append((payer, incoming, receipt))
    return page


def audit():
    data = load(HERE / "books.json.gz")
    chart = data["chart"]
    arms = data["arms"]

    def ticket(t):
        u, v, out, incoming, issue, receipt = t
        assert 0 <= out <= 255 and out % 8 < 3 and issue > 0
        assert chart[str(u)][1][out % 8] == v
        if v is None:
            assert incoming is None and receipt is None
        else:
            assert 0 <= incoming <= 255 and 3 <= incoming % 8 < 6 and receipt > 0
            assert chart[str(v)][2][incoming % 8 - 3] == u
            assert out // 8 == incoming // 8

    def walk(w):
        assert w and w[-1][1] is None
        for t in w:
            ticket(t)
        assert all(t[1] == nxt[0] for t, nxt in pairwise(w))
        return [(t[0], t[1]) for t in w]

    def native_order(pilot, science):
        prior_out, prior_in = {}, {}
        for u, v, out, _, issue, receipt in [*pilot, *science]:
            if u in prior_out:
                k, n = prior_out[u]
                assert out % 8 == (k + 1) % 3 and issue == n + 1
            prior_out[u] = (out % 8, issue)
            if v is not None:
                if v in prior_in:
                    assert receipt == prior_in[v] + 1
                prior_in[v] = receipt

    assert set(arms) == {"original", "sham", "active"}
    ticket(data["start"])
    assert data["start"][1] == A and data["start"][5] == 802
    output = {}
    for case, shot in arms.items():
        pilot, w = shot["pilot"], shot["science"]
        if case == "original":
            assert not pilot
        else:
            assert len(pilot) == 103 and pilot[0][0] == {"active": 4849, "sham": 295}[case]
            assert all(u not in (A, B) and v not in (A, B) for u, v in walk(pilot))
        route = walk(w)
        native_order(pilot, w)
        visits = [i for i, t in enumerate(w) if t[0] in (A, B)]
        assert [w[i][0] for i in visits] == [A, A, B, B, B, A]
        assert set(shot["tasks"]) == set(map(str, visits))
        for i in visits:
            priced = shot["tasks"][str(i)]
            assert len(priced) == 2
            for at, (zero, one) in zip((A, B), priced, strict=True):
                current = at == w[i][0]
                assert (zero is not None) == current and one and one[0] == at
                ticket(one)
                if current:
                    assert zero == one == w[i]
        a = [i for i in visits if w[i][0] == A]
        b = [i for i in visits if w[i][0] == B]
        assert a[1] - a[0] == b[1] - b[0] == 6 and b[0] - a[1] == 18
        assert [sum(left < i < right for i in b) for left, right in pairwise(a)] == [0, 3]
        assert [t[4] for t in w if t[0] == B] == [1383, 1384, 1385]
        assert [t[5] for t in w if t[1] == B] == [1380, 1381, 1382]
        expected_last = (380, 2) if case == "active" else (400, 22)
        assert (a[2] - a[1], b[2] - b[1]) == expected_last
        response = w[b[1] : b[2]]
        assert response[0][:2] == [B, C] and response[-1][:2] == [C, B]
        interim = [t[5] for t in response[1:] if t[1] == C]
        assert interim == ([] if case == "active" else [1293, 1294])
        assert response[-1][4] == 1297
        output[case] = (a, b, interim)
    for case in ("sham", "active"):
        for u in (A, B):
            assert local(arms[case]["science"], u) == local(arms["original"]["science"], u)
    assert [(a, b) for a, b, *_ in arms["original"]["science"]] == [
        (a, b) for a, b, *_ in arms["sham"]["science"]]
    return output


def check_tails():
    unprepared = HERE.parents[4] / "unprepared"
    particles = HERE.parents[7]
    standard = load(particles / "joint/pair_line/return_scan/natural/books.json.gz")
    standard.update(load(unprepared / "natural.json.gz"))
    ensemble = load(unprepared / "seeds202.json.gz")
    assert set(ensemble) == set(map(str, range(1478, 1493)))
    assert set(standard) == {"0", "1", "2", "3", "4", "5", "202"}
    for row in [*standard.values(), *ensemble.values()]:
        records = row["lastWalk"]
        assert records[-1][1] is None
        assert all(t[1] == nxt[0] for t, nxt in pairwise(records))
        assert all(v == 1 for v in Counter((r[0], r[1]) for r in records).values())
    return len(standard) + len(ensemble)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for key, (a, b, c) in audit().items():
        print(key, "A encounters", a, "B encounters", b, "intervening receipts at 3621", c)
    print("Distinct directed payments throughout all", check_tails(), "archived final walks.")
