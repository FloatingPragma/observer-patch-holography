"""Can a fixed job price reproduce the pulse on jointly regular releases?"""

from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "frequency/domain/read.py"))
F, X, D, V = P["R"], P["X"], P["D"], P["V"]
AB = (34, 37)
CHECKS = {
    (): 0,
    (34,): 1,
    (37,): 1,
    AB: 2,
    (14, 37): 1,
    (23, 37): 1,
    (8, 23): 1,
    (8, 34): 0,
}


def rate(pages, slots, reports):
    a, b = F["measuring"](pages, slots, reports)
    if [n for _, n in a] == [n for _, n in b]:
        for q in range(3):
            if F["regular"](q, a, 30) and F["regular"](q, b, 12):
                return q


def native():
    raw = decompress((HERE / "extra.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "7fe2e96cc321f46e360e8c8c659918a56e3e03d956a1c0342497692c60afa223"
    )
    extra = json.loads(raw)
    for (flip, cold, panel), (other, opening, more) in zip(
        F["archive"](), extra, strict=True
    ):
        assert (flip, cold) == (other, opening)
        slots, h0, lane = X["initial"](1744, flip, cold)
        hands, probes, windows = {}, {}, {}
        for (starts, a, b), (setup, trigger, pages, probe), reports in panel + more:
            p = tuple(starts)
            if p not in CHECKS or a != 240 or b != 240:
                continue
            h, turn = h0, lane
            for u, book in zip(p, setup, strict=True):
                h, turn, observed = X["replay"](h, slots, [u], turn)
                assert observed == book
            end, turn = F["replay"](h, slots, turn, a, b, trigger, pages)
            assert h == end and probe == X["replay"](end, slots, [26], turn)[2]
            assert rate(pages, slots, reports) == CHECKS[p]
            hands[p] = end
            probes[p] = probe
            windows[p] = pages["11"][600:840]
        assert hands.keys() == CHECKS.keys()
        assert windows[(37,)] == windows[23, 37] != windows[AB]
        assert {
            v for v in V if probes[AB].get(str(v)) != probes[23, 37].get(str(v))
        } == {20, 23, 29, 34}
        assert [F["price"](hands[p]) for p in ((), (34,), (37,), AB, (23, 37))] == [
            0,
            1,
            1,
            2,
            2,
        ]

        def book(p, v, bids=()):
            return X["RUN"](D, slots, hands[p], [*bids, v])[1][-1][1]

        def counts(p, v):
            w = book(p, v)
            return tuple(
                sum(x >= 251 for x in bytes.fromhex(w.get(str(k), ""))) for k in V
            )

        covered = set()
        for p, total in [((14, 37), 32), ((23, 37), 34), ((34,), 37)]:
            covered.update(v for v in V if counts(p, v) == counts(AB, v))
            assert len(covered) == total
            print("Probe sites remaining after", p, sorted(set(V) - covered))
        assert set(V) - covered == {13}
        for u in V:
            b = {12: 15, 23: 12}.get(u, u)
            assert book((8, 23), 13, [u]) == book((8, 34), 13, [b])
        print(
            "Priority",
            flip,
            "identical 13/16 books",
            [probes[AB][str(u)] for u in (13, 16)],
            "37 + 1 probes excluded",
        )
    return slots, h0


def signed(slots, h0):
    """Even a single fixed task using all signed books has a counterexample."""
    groups = {0: [], 1: [], 2: []}
    starts = [(u,) for u in V] + list(combinations_with_replacement(V, 2))
    for p in starts:
        h, trace, _ = X["RUN"](D, slots, h0, p)
        _, pages, reports, *_ = P["project"](h, trace[-1][0], slots)
        q = rate(pages, slots, reports)
        if q is not None:
            bids = [X["RUN"](D, slots, h, [u])[0] for u in V]
            groups[q].append((p, h, bids))
    assert [len(g) for g in groups.values()] == [241, 360, 1]

    def path(h, u):
        # A single grant moves one at a time. The complete ordered path
        # determines every signed probe posting, including the final debit.
        h = h.copy()
        route = bytearray()
        while u != 38:
            d = h[u]
            h[u] = (d + 1) % 3
            u = D[u][d]
            route.append(u)
        return bytes(route)

    for v in V:
        forbidden = {path(g, v) for _, h, bids in groups[0] for g in [h] + bids}
        trapped = [
            p for p, _, bids in groups[1] if all(path(g, v) in forbidden for g in bids)
        ]
        assert len(trapped) >= 3
        print(
            "Probe", v, "excluded by", len(trapped), "one-rate starts, e.g.", trapped[0]
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    signed(*native())
