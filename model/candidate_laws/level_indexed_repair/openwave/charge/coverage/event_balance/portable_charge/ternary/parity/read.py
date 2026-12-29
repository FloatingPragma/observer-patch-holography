"""Which grounded binary stock-and-door meters agree with the priced Level 0 cuts?"""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[6]
TERNARY = run_path(str(HERE.parent / "read.py"))
BINARY = run_path(str(LAW / "openwave/charge/check_halves.py"))
DONORS = (
    LAW
    / "experiments/local_service/screening/neutral_field/probe"
    / "fixed_sites/blind_meter/donors"
)
SITES = (0, 1, 28, 29, 14, 15)


def panel_parity(cut, weights):
    """Stocks are restored and exits grounded. Sum only the changes in paid ready sides."""
    value = 0
    for u, (peers, _) in cut["roster"].items():
        steps = [(weights[u] + weights[v]) % 2 for v in peers]
        assert sum(steps) % 2 == 0
        value += sum(steps[: cut["after"][u]]) - sum(steps[: cut["before"][u]])
    return value % 2


def audit():
    # This parent check pairs each issue in all forty three-door controls to its recipient.
    ternary, _ = TERNARY["calibrations"]()
    cuts = list(TERNARY["cuts"]())
    triples = TERNARY["load_books"](HERE.parents[1] / "receipts.json.gz")
    full = {
        int(u): mount["roster"][u][0]
        for mount in triples.values()
        for u in mount["turns"]
    }
    assert set(full) == set(range(40))
    modes = BINARY["parity_basis"]([full[u] for u in range(40)])
    assert len(modes["basisSupports"]) == 12
    site_words = modes["siteSignatures"]
    assignments = [
        tuple((word & mask).bit_count() % 2 for word in site_words)
        for mask in range(1 << 12)
    ]
    assert len(set(assignments)) == 4096
    for home, expected in ((19, 1024), (16, 256), (15, 64)):
        assignments = [q for q in assignments if q[2 * home] == q[2 * home + 1] == 0]
        assert len(assignments) == expected

    observed = Counter()
    for q in assignments:
        weights = (*q, 0)  # physical collector uses ID 40 in each archived roster
        assert all(
            (q[u] + sum(q[v] for v in peers)) % 2 == 0 for u, peers in full.items()
        )
        data = {}
        for cut in cuts:
            bit = panel_parity(cut, weights)
            assert bit == sum(q[u] for u in cut["sources"]) % 2
            if len(cut["sources"]) == 1:
                site = cut["sources"][0]
                assert data.setdefault(site, bit) == bit
        observed[tuple(data[u] for u in SITES)] += 1
    assert observed == Counter(product((0, 1), repeat=6))
    for remote in product((0, 1), repeat=4):
        assert {bits[:2] for bits in observed if bits[2:] == remote} == set(
            product((0, 1), repeat=2)
        )

    earlier = run_path(str(DONORS / "read.py"))
    raw = earlier["load"]("books")
    scores = earlier["score"](raw, earlier["decode"](raw["doors"], raw["trials"]))
    old_weights = {row["donor"]: row["residue"] % 2 for row in scores["sources"]}
    # These physical neighbours have the very same order. The old data named the sink 38.
    original = next(c for c in cuts if c["collector"] == 19)
    assert all(
        raw["doors"][u] == [38 if v == 40 else v for v in peers]
        for u, (peers, _) in original["roster"].items()
    )
    old = (*[old_weights[u] for u in range(38)], 0, 0, 0)
    assert all(
        (old[u] + sum(old[v] for v in peers)) % 2 == 0 for u, peers in full.items()
    )
    assert [u for m in (19, 16, 15) for u in (2 * m, 2 * m + 1) if old[u]] == [30]
    references = {}
    for cut in cuts:
        if cut["collector"] == 19:
            bit = panel_parity(cut, old)
            assert bit == sum(old[u] for u in cut["sources"]) % 2
            if len(cut["sources"]) == 1:
                u = cut["sources"][0]
                references[u] = (TERNARY["residue"](cut, ternary), bit)
    assert [references[u] for u in SITES] == [
        (1, 0),
        (2, 0),
        (1, 1),
        (2, 0),
        (0, 1),
        (0, 1),
    ]
    assert len(cuts) == 39
    return len(observed), len(cuts), references


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    n, cuts, older = audit()
    print(f"{n} distinct six-bit signatures verified on {cuts} cuts.")
    print("Collector 19: (ternary residue, earlier parity) at the six workers:", older)
