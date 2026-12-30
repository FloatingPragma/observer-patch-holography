"""Read bilateral local bids and the shared guide and clock on this exposure."""

from math import comb, log2
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "read.py"))
G = SOURCE["CLOCK"]["G"]
signed, load, peers = SOURCE["signed"], SOURCE["load"], G["R"]["P"]["peers"]


def bid(home, offers):
    assert len(offers) == 3
    bought = []
    for n, pages in enumerate(offers):
        books, parents = signed(pages, False)
        if not books:
            assert not parents
            continue
        assert len(books) == 2 and len(parents) == 1
        (receiver, index), payer = next(iter(parents.items()))
        assert receiver in peers(home) and index == 0 and payer == (home, 0)
        assert [e[:2] for e in books[home]] == [("out", receiver)]
        assert [e[:2] for e in books[receiver]] == [("in", home)]
        bought.append(n)
    assert bought in ([1, 2], [2])
    return bought[0]


def main():
    data = load(HERE / "bids.json.gz")
    controls = load(HERE.parent / "source.json.gz")
    vacant = controls["0/vacant"]
    pages = vacant["pages"]
    depths = {int(u): d for u, d in data["depths"].items()}
    seen = {164}
    front = {164}
    for d in range(1, 6):
        front = {v for u in front for v in peers(u)} - seen
        seen.update(front)
        assert {u for u in depths if depths[u] == d} == front.intersection(depths)
    assert not (set(depths) & set(map(int, pages))) and len(pages) == 802
    assert sorted(depths.values()) == [1, 3, 4, 4, 4, 4, 4, 5, 5, 5, 5, 5, 5]
    outer = sorted(u for u in depths if depths[u] == 5)
    inner = sorted((u for u in depths if depths[u] < 5), key=lambda u: (depths[u], u))[
        : len(outer)
    ]
    assert data["cases"] == {
        "vacant": [],
        "full": sorted(depths),
        "inner": inner,
        "outer": outer,
    }
    assert set(data["trials"]) == set(data["cases"])
    for label, result in data["trials"].items():
        anchors = result["at370"]
        assert set(anchors) == {"1945", "1950"}
        assert all(
            vacant["check"]["at370"][u] == word and pages[u].startswith(word)
            for u, word in anchors.items()
        )
        assert set(result["assays"]) == {"opening", "mark"}
        wanted = set(data["cases"][label])
        for prices in result["assays"].values():
            assert set(map(int, prices)) == depths.keys()
            assert {u for u in depths if bid(u, prices[str(u)]) == 1} == wanted

    # Verify the independent guide clock, its feedback and the contacted control.
    header = load(HERE.parents[1] / "early.json.gz")["answer"]
    period = load(HERE.parents[1] / "period.json.gz")
    for crossed, condition in [(False, "vacant"), (True, "vacant"), (True, "occupied")]:
        shot = controls[f"{int(crossed)}/{condition}"]
        result = SOURCE["check_case"](
            shot, crossed, condition, header, period, signed(shot["pages"], False)
        )
        assert bool(result) == (not crossed or condition == "occupied")

    k = len(depths)
    possible = comb(k, len(outer))
    print(
        f"{k} independently priced homes, {2**k} profiles; {possible} with six occupied."
    )
    print(
        f"Conditional uncertainty for uniform subsets: {k} bits; uniform six: {log2(possible):.6f} bits."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
