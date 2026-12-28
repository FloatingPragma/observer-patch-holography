"""Score initial defects, complete science cuts, and a donor-blind late question."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
parent = runpy.run_path(str(HERE.parent / "read.py"))
changes, meter, read_books, readings, signed = (
    parent[k] for k in ("changes", "meter", "read_books", "readings", "signed")
)


def tickets(frames, roster):
    out = []
    for frame in frames:
        local, paid = read_books(frame, roster)
        assert sum(paid.values()) == 1
        u, v, bits = next(iter(paid))
        assert bits == 0 and local == {u: [("out", v, 0)], v: [("in", u, 0)]}
        out.append((u, v))
    return out


def word(frames, u):
    return "".join(f.get(str(u), "") for f in frames)


def check(panel, roster, reporters, support):
    target, upstream, via, join, opposite, same, witness = panel["guide"]
    sites = set(panel["guide"])
    weight, offset = meter(roster, support, reporters)
    q = signed(weight[target])
    assert q in (-1, 1) and signed(weight[opposite]) == q and signed(weight[same]) == -q
    assert all(weight.get(u, 0) == 0 for u in (join, via, upstream, witness))
    assert len(reporters) == 85 and len(weight) == 36
    arms = {(a["hole"], a["source"]): a for a in panel["arms"]}
    assert set(arms) == {(h, s) for h in (False, True) for s in (None, opposite, same)}
    base, reference = readings(
        arms[False, None]["reads"][0], roster, reporters, weight, offset
    )
    assert base == Counter({u: int(u != witness) for u in sites})
    fresh = {
        s: roster[str(s)][0][(roster[str(s)][0].index(join) + 1) % 3]
        for s in (opposite, same)
    }
    assert len(set(fresh.values()) - sites) == 2
    assert roster[str(join)][0][(roster[str(join)][0].index(via) + 1) % 3] == same

    for (hole, source), arm in arms.items():
        assert arm["grants"] == ([] if source is None else [source])
        path = (
            []
            if source is None
            else [source, join, via, upstream, target] + ([] if hole else [witness])
        )
        science = tickets(arm["frames"], roster)
        assert science == list(zip(path, path[1:]))
        assert len(arm["reads"]) == len(science) + 1
        holdings = base.copy()
        charge = Counter()
        if source is not None:
            holdings[source] += 1
            charge[source] = signed(weight[source])
        if hole:
            holdings[target] -= 1
            charge[target] = -q
        total = signed(sum(charge.values()))
        for i, row in enumerate(arm["reads"]):
            if i:
                u, v = science[i - 1]
                assert holdings[u] == 2
                holdings[u] -= 1
                holdings[v] += 1
                moved = weight.get(v, 0)
                charge[u] -= moved
                charge[v] += moved
            measured, local = readings(row, roster, reporters, weight, offset)
            assert set(measured) == sites and measured == holdings
            residual = changes(local, reference)
            assert residual == {u: signed(v) for u, v in charge.items() if signed(v)}
            assert signed(sum(residual.values())) == total
        if source is not None and hole:
            assert holdings == base
            assert residual == {source: signed(weight[source]), upstream: -q}
            assert total == (0 if source == opposite else q)

        inquiry = tickets(arm["inquiry"], roster)
        if source is None:
            expected = [join, via, upstream, target] + ([] if hole else [witness])
        elif source == same:
            expected = [join, same, fresh[same]]
        else:
            expected = [join, same, join, opposite, fresh[opposite]]
        assert inquiry == list(zip(expected, expected[1:]))
        # Blind score from only the two fresh stations' new incoming words.
        for s, receiver in fresh.items():
            assert not word(arm["frames"], receiver)
            receipt = bytes.fromhex(word(arm["inquiry"], receiver))
            if source == s:
                assert len(receipt) == 1
                assert receipt[0] == 3 + roster[str(receiver)][1].index(s)
            else:
                assert not receipt
    for hole in (False, True):
        a, b = (arms[hole, s]["frames"] for s in (opposite, same))
        assert a[1:] == b[1:]
        for u in (via, upstream, target, witness):
            assert word(a, u) == word(b, u)
    return q, sum(len(a["reads"]) for a in arms.values())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    with gzip.open(HERE / "books.json.gz") as file:
        data = json.load(file)
    coverage, cuts = set(), 0
    for panel in data["panels"]:
        sign, n = check(
            panel,
            data["rosters"][panel["priority"]],
            data["reporters"],
            data["support"],
        )
        coverage.add((panel["priority"], sign))
        cuts += n
    assert len(data["panels"]) == 4 and coverage == {
        (p, q) for p in (0, 1) for q in (-1, 1)
    }
    print(
        f"24 preparations and {cuts} signed/work cuts. Both signs fill either vacancy."
    )
    print("Eight active vacancy trials: total sign 0 on four, nonzero on four.")
    print(
        "Fresh receivers identify the donor on all 16 active inquiries; eight blanks activate neither."
    )
