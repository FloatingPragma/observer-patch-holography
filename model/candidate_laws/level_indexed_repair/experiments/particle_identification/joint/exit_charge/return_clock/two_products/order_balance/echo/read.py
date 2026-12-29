"""Time the reply by its payers and receivers and match the complete bare sibling."""

from collections import Counter
from itertools import chain
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PRIOR = runpy.run_path(str(HERE.parent / "read.py"))
load, decode = PRIOR["BASE"]["load"], PRIOR["decode"]


def words(cuts, site):
    return bytes.fromhex("".join(c.get(str(site), "") for c in cuts))


def one(attempt, roster, u, v):
    code, entries = attempt
    assert code == 0
    assert decode(entries, roster) == (Counter({(u, v): 1}), Counter({v: 1}))
    return entries


def main():
    data = load(HERE / "books.json.gz")
    archive = load(HERE.parent / "books.json.gz")
    ring, rim = data["ring"], data["rim"]
    assert (ring, rim) == (archive["ring"], archive["rim"])
    measured = {}
    assert len(data["groups"]) == len(archive["groups"]) == 2
    for order, (g, old) in enumerate(
        zip(data["groups"], archive["groups"], strict=True)
    ):
        roster = g["roster"]
        assert all(row == old["roster"][u] for u, row in roster.items())
        for programme, earlier in (("34", "AB"), ("43", "BA")):
            science = old["cases"][earlier]
            outcomes = PRIOR["audit"](
                science,
                old["roster"],
                ring + rim,
                [(int(c), int(c)) for c in programme],
            )[0]
            assert {j for deposits in outcomes for j in deposits} == {1, 2, 3, 4}
            for marked in (0, 1):
                past = []
                for c, row, original in zip(
                    programme, g["cases"][f"{marked}/{programme}"], science, strict=True
                ):
                    i = int(c)
                    u, v = ring[i], rim[i]
                    pilot = roster[str(v)][0][0]
                    destination = u if marked else pilot
                    assert row["science"] == [
                        cut["entries"] for cut in original["cuts"]
                    ]
                    assert row["prefix"] == 1
                    assert not words(past, u) and not words(past, v)
                    cut = row["science"][0]
                    edges, _ = decode(cut, roster)
                    assert edges[u, v] == 1 and edges.total() == 2
                    assert roster[str(u)][0].index(v) == 1
                    assert words([cut], u) == (b"\x01\x02" if i == 3 else b"\x00\x01")
                    assert list(words([cut], v)) == [3 + roster[str(v)][1].index(u)]
                    assert row["reply"][:-1] == [[8, {}]]
                    assert row["off"][:-1] == [[8, {}]] * 2
                    reply = one(row["reply"][-1], roster, v, destination)
                    assert row["reply"][-1] == row["off"][-1]
                    if marked:
                        # The issue is dated at local credit zero for either emitter.
                        # Only the return increments its credit on this isolated copy.
                        assert words([cut, reply], u)[-1] == 3 + roster[str(u)][
                            1
                        ].index(v)
                        assert sum(byte >= 3 for byte in words([cut, reply], u)) == 1
                        assert words([reply], v) == bytes([roster[str(v)][0].index(u)])
                        early, late = row["early"], row["late"]
                        assert len(early) == len(late) == 2 and early == late[::-1]
                        mark = one(early[0], roster, pilot, v)
                        assert one(early[1], roster, v, u) == reply
                        assert not words([mark], u)
                        for preceding, succeeding in (([mark], []), ([], [mark])):
                            upto = [cut, *preceding, reply]
                            assert sum(b >= 3 for b in words(upto, v)[:-1]) == 1 + len(
                                preceding
                            )
                            assert words(chain(upto, succeeding), u) == words(
                                [cut, reply], u
                            )
                        endpoints = (words([cut, reply], u), words([cut, reply], v))
                        assert measured.setdefault((order, i), endpoints) == endpoints
                    else:
                        assert not words([reply], u)
                    past.extend(row["science"])
    print(
        "AB and BA at both priorities: A and B issue at credit 0; each receives the reply at credit 1."
    )
    print(
        "Price to reply: one grant after capture, two without that release. Bare catchers reply off the tested link."
    )
    print(
        "Early/late pilot: 1/0 extra handling receipts; identical emitter books. All four untouched sibling deposits reproduce."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
