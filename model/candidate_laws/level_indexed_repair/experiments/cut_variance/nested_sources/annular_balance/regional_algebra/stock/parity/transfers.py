"""Check matched funding transfers and the local parity witness on opening 1525."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ANN = HERE.parents[2]


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions to verify the archived records.")
    lib = run_path(str(HERE / "fresh/read.py"))
    archived = lib["load"](HERE / "fresh/books.json.gz")["1525"]["arms"]
    geo = lib["load"](ANN.parents[1] / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    rims = run_path(str(ANN.parents[1] / "shared/measure.py"))["rims"]
    cuts = list(rims(sites, geo["sink"]))

    widths = {}
    for cut in (3, 4, 5):
        homes = sorted(cuts[cut][0])
        interior = {
            k: tuple(v["source"].get(str(h), "") for h in homes)
            for k, v in archived.items()
        }
        counts = Counter(interior.values())
        widths[cut] = {k: counts[book] for k, book in interior.items()}
        if cut == 3:
            assert interior["3/0"] != interior["6/0"]
            assert interior["2/0"] == interior["4/0"]
        else:
            assert len(counts) == 16

    # The outer cut resolves every joint history, so the widths are counts
    # of genuinely distinct completions at the smaller cut.
    d = widths[3]
    assert Counter(d.values()) == {1: 9, 2: 4, 3: 3}
    for j, k, expected in [(2, 1, (3, 1)), (5, 3, (2, 1)), (3, 6, (1, 1))]:
        assert j.bit_count() == k.bit_count()
        assert (d[f"{j}/0"], d[f"{k}/0"]) == expected

    outcomes = Counter()
    for label, arm in archived.items():
        lib["audit_source"](label, arm["source"], sites, geo["sink"])
        parity = lib["signs"](label)[0][1]
        slots = (w & 7 for w in bytes.fromhex(arm["source"].get("0", "")))
        payer = next((sites[0]["priority"][s - 3] for s in slots if s >= 3), None)
        outcomes[parity, payer] += 1
    assert outcomes == {(1, 5): 6, (1, None): 2, (-1, 5): 3, (-1, 3): 1, (-1, None): 4}

    # Opposite offsets on these two settings preserve both original tilts.
    assert lib["signs"]("3/0")[0] == lib["signs"]("6/0")[0]
    print("Verified the two matched transfers, the tie and 0's first-receipt witness.")


if __name__ == "__main__":
    main()
