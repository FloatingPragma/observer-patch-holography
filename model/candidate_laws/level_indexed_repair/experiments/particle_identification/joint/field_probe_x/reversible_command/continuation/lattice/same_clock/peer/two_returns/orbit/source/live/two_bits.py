from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "witness.py"))
L = W["L"]
load = W["load"]


def read_u(word, door):
    """Index by complete triples of U issues. Only the F receipts between them count."""
    groups = word.split(bytes(range(3)))
    assert not groups[0] and len(groups) > 105
    assert all(all(3 <= op < 6 for op in block) for block in groups[1:105])
    return [None] + [int(3 + door in block) for block in groups[1:105]]


def tags(pairs, bits):
    """Join F's admitted indices to the same U book. No second copy."""
    data = []
    for i in (0, 1, 2):
        accepted = list(L["keep"](L["dates"](pairs), i))
        assert len(accepted) == 8
        starts = tuple(j for t, j, v in accepted if v == 7)
        answers = tuple(2 * bits[t - 1] + bits[j + 4] for t, j, v in accepted)
        assert all(
            bits[t - 1] == pairs[t - 2][0] and bits[j + 4] == pairs[j + 3][0]
            for t, j, _ in accepted
        )
        data.append((starts, tuple(answers.count(n) for n in range(4))))
    return data


def recover(bits, reply, g):
    """U's own book and a single comparison with V, on this three-command family."""
    start = g + {(1, 1): 0, (0, 1): 5, (0, 0): 4}[bits[g + 1], reply]
    # During the first two moving rotations the V omission follows U's by one.
    for j in range(37, 59, 3):
        code = sum(
            (bits[j - d] == bits[j + 1 - d]) << k for k, d in enumerate((0, 2, 1))
        )
        yield j + 2, j, code, bits[j + 1]
    if start == g + 5:
        # The first 7 is the rejected one. Do not restart the guard afterwards.
        yield g + 2, g, 7, bits[g + 1]
    for j in range(start, start + 12, 3):
        yield j + 2, j, 7, bits[j + 1]


def check():
    orig = load(
        "shift", "5290a9c99ef85759bd6b7f733a8d7ed44e7c7f1a2bdb39bbc88d39b71e7f8eeb"
    )
    public = load(
        "payee", "b0bf49f02eacf2e01f029cbb91e00846afbbd5c3d9a2dce2c3944d6a29522bb8"
    )
    third = load(
        "third", "e8725abb128d55091edd7c72c37ad9ee2bdd6bfed4571e5c4d528e7db56ca9dc"
    )
    for (sites, q, g, c, runs), ((f, u), marked), other in zip(
        orig, public, third, strict=True
    ):
        chart = {int(k): v for k, v in c.items()}
        leaf = chart[f][0].index(sites[6])
        reports = []
        for k, (run, marks) in enumerate(
            zip([*runs, other], [*marked, other["marks"]], strict=True)
        ):
            words = {int(i): bytes.fromhex(w) for i, w in run["words"].items()}
            assert W["delivered"](words, chart, (f, u)) == marks
            pairs = tuple(L["payments"](words[f], leaf))[:104]
            assert pairs == L["project"](
                leaf, chart[sites[6]][0].index(f), q, 0, 0, 0, g + k
            )
            bits = read_u(words[u], chart[u][1].index(f))
            assert bits[1:] == [a for a, b in pairs]
            v = chart[f][0][(leaf + 1) % 3]
            both = L["SRC"]["ORBIT"]["payees"](run["words"], chart, sites)
            assert pairs == tuple((x, y) if sites[0] == u else (y, x) for x, y in both)
            reply = read_u(words[v], chart[v][1].index(f))[g + 2]
            for i in L["SHARP"]:
                assert list(L["keep"](recover(bits, reply, g), i)) == list(
                    L["keep"](L["dates"](pairs), i)
                )
            reports.append(tags(pairs, bits))
        assert runs[1]["words"][str(u)] == other["words"][str(u)]
        assert marked[1][1] == other["marks"][1]
        assert {
            key
            for key in runs[1]["words"]
            if runs[1]["words"][key] != other["words"][key]
        } == {str(f), str(v)}
        assert [r[0][0][0] for r in reports] == [g, g + 5, g + 4]
        usual = [(0, 2, 2, 4), (0, 1, 1, 6), (0, 2, 2, 4)]
        changed = [(0, 2, 2, 4), (0, 2, 1, 5), (0, 3, 2, 3)]
        assert [[data for _, data in r] for r in reports] == [usual, changed, usual]
        print(f, u, v, "first fixed indices", [r[0][0][0] for r in reports])
        print("two U bits in L order 00,01,10,11", [r[1][1] for r in reports])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
