"""Weigh each quiet preparation and apply both physical choices to its blank."""

from copy import deepcopy
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "between_jobs.py"))
E = B["E"]
C = E["C"]
F = run_path(str(HERE / "first_job.py"))
CASES = (0, 3, 5, 6)
FILE = HERE / "choice_price.json.gz"


def acquire():
    def sample(release, local, peers, rev, pay, nodes):
        chart = E["panel"](202, 0)[0]
        c, p, s = E["CMP"], E["PAY"], E["S"]
        u = E["U"]
        assert local == nodes[u] and set(peers) == {nodes[w] for w in (c, p, s)}

        def protocol(x):
            v = [u, c] if x else [u, s, c]
            actors = list(dict.fromkeys(v + [a for k in v for a in chart[k][0]]))
            bank = deepcopy(release)
            assert not any(len(bank.words(nodes[k])) for k in actors)

            def books():
                return [bank.words(nodes[k]).tobytes().hex() for k in actors]

            def until(n, who):
                door = C["arrivals"](chart, who, u)
                while bank.words(local).tobytes().count(door) < n:
                    assert not bank.settled
                    bank.advance(limit=1, reverse=rev)

            appointments = (
                [(5, p, c), (5, s, c), (6, p, c), (6, s, c)]
                if x
                else [(5, p, c), (6, p, s)]
            )
            cuts = []
            for n, whom, buyer in appointments:
                until(n, whom)
                sizes = [len(bank.words(nodes[k])) for k in actors]
                jobs = []
                for actor in (u, buyer):
                    ticket = pay(bank, nodes[actor])
                    jobs.append(None if ticket is None else list(map(int, ticket)))
                cuts.append([sizes, [jobs]])
            early = books()
            until(10, s)
            return [cuts, early, books()]

        return [
            protocol(True),
            protocol(False),
            B["scan"](deepcopy(release), local, peers, rev, pay),
        ]

    return E["acquire"](True, tester=sample, choices=CASES)


DIGEST = "41aa96559bd64225bfe1e2c493067987d236e5bef1d15f00c17572bdb9655adb"


def check():
    raw = decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if "--renew" in sys.argv:
        assert raw == acquire()
    first = F["read"]("first_job", "C")
    mixed = F["read"]("mixed_job", "mixed")
    chart, m, roster = E["panel"](202, 0)
    u, c, p, s = E["U"], E["CMP"], E["PAY"], E["S"]
    actors = (u, c, p, s)
    g, y = 65252, 65163
    old = E["load"]()
    labels = {}
    tickets = {}
    observed = {}
    tables = {
        (0, 1): ("11", 15, (65178, 18, 17)),
        (3, 1): ("10", 15, (65176, 17, 18)),
        (5, 1): ("01", 14, (65176, 17, 18)),
        (6, 1): ("00", 15, None),
        (3, 0): ("01", 14, (65176, 17, 17)),
    }
    proofs = {}
    for lev, rev, pr, i, d, o, start, price, test, final, probes in json.loads(raw):
        assert (lev, pr, d) == (202, 0, "base")
        before = C["pages"](roster, start)
        assert before[g] == bytes([1, 2, 0]) * o
        assert before[y] == bytes([C["arrivals"](chart, g, y)]) * o
        assert sum(map(len, before.values())) == 6 * o
        work = C["after"](roster, before, test)
        assert len(work[y]) == C["issues"](work[y]) == 1 and price == 2 - o
        assert sum(map(len, work.values())) == 2
        assert proofs.setdefault((rev, i), work) == work
        q = C["after"](roster, before, final)
        for w in before, work, q:
            C["check_books"](chart, w)
        if i == 3:
            assert old[lev, rev, pr, i, d, o] == q
        ref = E["paths"](lev, pr, old[lev, rev, pr, 1, d, 1])
        matched = E["agrees"](E["paths"](lev, pr, q), ref)
        assert matched == ((i, o) in tables)
        if matched:
            B["times"](q)
        x, ytest, samples = probes
        groups = B["groups"](q[u])
        assert len(samples) == 16
        word = "".join(
            str(B["tickets"](chart, u, q, a, groups[17 + j][-1]))
            for j, a in enumerate(samples)
        )
        assert word == (
            "2010" * 4
            if o or i in (0, 3)
            else "1020" * 4
            if i == 5
            else "1010102010201020"
        )
        k = lev, rev, pr, i, ""
        if o:
            assert x == first[k][1] and ytest == mixed[k][1]
        xs = F["check_arm"](x, chart, actors, c, "AAAA")[0]
        ys = F["check_arm"](ytest, chart, actors, None, "CS")[0]
        assert x[0][0][1] == ytest[0][0][1]
        for records, arm in ((xs, x), (ys, ytest)):
            for w, n in zip(records, arm[0][0][0], strict=True):
                if w in q:
                    assert records[w][:n] == q[w][:n]
        wx, wy = (F["clock"](a[u], chart, *actors)[0] for a in (xs, ys))
        pair = str(int(wx[1] != wx[3])) + wy[4]
        print(rev, i, price, word[:8], pair, wx, wy, flush=True)
        assert (rev, i, o) not in labels and (
            rev in (True, False) and i in CASES and o in (0, 1)
        )
        labels[rev, i, o] = pair
        if not o:
            assert pair == "01"
        if matched:
            # Only C's first and third opportunities in X. Read both endpoints.
            initial = x[0][0][1][0]
            ticket = x[0][2][1][0][1]
            assert initial[1][:5] == [c, 65176, 2, 3, 14]
            tag = initial[1][-1], None if ticket is None else (ticket[1], *ticket[4:])
            assert (pair, *tag) == tables[i, o]
            tickets[rev, i, o] = initial
            observed[rev, i, o] = tag
    assert len(labels) == 16 and len(observed) == 10
    for rev in (False, True):
        assert tickets[rev, 3, 0] == tickets[rev, 5, 1]
        assert len({observed[rev, i, o] for i, o in tables}) == 5
    # Quiet supports and their four translates plus the distinct eight-step train.
    model = run_path(str(HERE / "purchase_clock.py"))
    assert model["dimension"](len(tables)) == 28
    return labels, observed


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--renew"]):
        raise SystemExit("Enable assertions. --renew repeats the native experiment.")
    check()
