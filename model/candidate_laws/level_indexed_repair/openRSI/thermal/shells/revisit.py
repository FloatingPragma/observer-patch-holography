"""Questions after a complete intake, including the next return. See REVISIT.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "committed.py"))
T = run_path(str(HERE / "triads.py"))


def check():
    W = C["W"]
    data = C["read"](HERE / "warning.json.gz", W["DIGEST"])
    words = {}
    for key, o, *_ in data:
        rev = key[0]
        for cut, arm in C["CUTS"].items():
            for n in (40, 60):
                r, w, t, p, tagged = C["trial"](o, rev, n, n, cut)
                original = r.report()
                h = w[23]
                assert len(set(tagged)) == 10
                assert words.setdefault((rev, arm), tagged) == tagged
                for j, count in ((2, 2), (10, 3)):
                    assert p[j] == (-40, 38)
                    assert h[t[j - 1] : t[j]] == [38]
                    assert h[: t[j]].count(40) == count
                assert (p[10], 1) not in tagged
                assert p[10] != p[0]
                assert t[0] == 31 and t[9:11] == (44, 45)
                if arm in "OL":
                    assert len(set(p[:10])) == 10
                    phase = [p[:10].index(label) for label in p]
                    waits = [(b - a - 1) % 10 + 1 for a, b in zip(phase, phase[1:])]
                    assert waits == [1] * 9 + [3] + [1] * 5 + [7 if arm == "O" else 1]
                    assert sum(waits) == (24 if arm == "O" else 18)
                else:
                    first = next(
                        i for i, label in enumerate(p, 23) if label not in p[:8]
                    )
                    assert first == (35 if arm == "E" else 37 + int(rev))

                # Lower and upper endpoints in two different books.
                r = W["Replay"](o, rev, 21, n, 38, n)
                for i in range(44):
                    if i == cut:
                        r.stock[40] += 1
                    r.step()
                assert all(r.full.values()) and r.peak == {21: 34, 38: 36}
                edges, _ = T["advances"](r, True)
                assert edges[19, 23][2] == 19
                assert edges[40, 23][4] == 22 - int(rev)
                assert edges[23, 40][44] == 8 and edges[23, 40][51] == 9
                assert edges[23, 19][54 if cut is None else 55] == 10
                assert r.finish().report() == original
    assert len(set(words.values())) == len(set(map(frozenset, words.values()))) == 6
    # At equal steps, separation ten is resolved by the later pair.
    for k in (9, 10):
        mean = sum(Q(2 * i, k + 1) for i in range(k + 1)) / (k + 1)
        assert 9 * mean == (Q(81, 10) if k == 9 else Q(90, 11))
    # Both branches of the additional cost exceed 0.001 if U/T <= 1.5.
    assert Q(6, 4400) > Q(1, 1000)
    assert Q(24, 891) / Q(22, 7) ** 2 / Q(3, 2) ** 2 > Q(1, 1000)
    assert Q(24, 891) / 3**2 < Q(81, 10)
    assert Q(81, 10) < Q(8101, 1000) < Q(90, 11)
    print(
        "24 trials. Six ten-answer sets, two independent enclosures, all returns verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
