"""Compare four equal-cost preparations on both sides of each paid boundary."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

LAB = Path(__file__).resolve().parents[2] / "experiments/cut_variance"
ROOT = LAB / "nested_sources/annular_balance"
M = run_path(str(ROOT / "motion_and_light/chords.py"))
R = M["R"]
KIT = run_path(str(LAB / "shared/measure.py"))
FULL = [[0], [1], [2], [3]]
COARSE = [[0, 2], [1], [3]]
READERS = (
    ((21,), (36,)),
    ((6, 36), (17, 59)),
    ((17, 59), (84,)),
    ((84,), (15, 121)),
    ((15, 121), (150,)),
)


def parts(books, homes):
    return KIT["classes"](
        [tuple(row.get(h, b"") for h in sorted(homes)) for row in books]
    )


def bits(book):
    return "".join("O" if (v & 7) < 3 else "I" for v in book)


def marker(books, sites):
    targets = {h for pair in READERS for homes in pair for h in homes}
    funded = targets | {n for h in targets for n in sites[h]["near"]}
    assert len(funded) == 26 and funded <= sites.keys()
    for h in targets:
        near = sites[h]["near"]
        assert len(set(near)) == 3
        assert all(h in sites[v]["near"] for v in near)
        words = {row.get(h, b"") for row in books}
        # Either possible starting lane. Stop by the first matching completion.
        candidates = [
            (w, bits(w) + tail) for w in words for tail in ("IIIOOO", "OOOIII")
        ]
        for (w, a), (v, b) in product(candidates, repeat=2):
            k = min(len(w), len(v))
            assert w == v or w[:k] != v[:k] or not b.startswith(a), (h, w, a, v, b)
    return len(funded) * 3


def certify(sites, boundaries, load, seed, masks):
    books = [
        R["decode"](load[seed]["arms"][f"{m}/{j}"]) for m, j in product(masks, (0, 3))
    ]
    for row, (mask, donor) in zip(books, product(masks, (0, 3)), strict=True):
        net = {h: bits(w).count("O") - bits(w).count("I") for h, w in row.items()}
        extra = {h for k, h in enumerate((9, 4, 6)) if mask & (1 << k)}
        assert {h: x for h, x in net.items() if x} == dict.fromkeys(extra | {donor}, 1)
    results = []
    for k, witnesses in enumerate(READERS, 3):
        left, right = map(set, zip(*boundaries[k][1]))
        a, b = parts(books, left), parts(books, right)
        if seed == "1502":
            assert a == (COARSE if k == 3 else FULL) and b == FULL
            for chosen, group in zip(witnesses, (left, right), strict=True):
                assert set(chosen) <= group
                assert parts(books, chosen) == a
        else:
            assert all(side == [[0, 1], [2, 3]] for side in (a, b))
        results.append(a)
    if seed == "1502":
        assert parts(books, (21, 6)) == parts(books, (36, 17)) == FULL
        assert all(
            [bits(row.get(h, b"")) for row in books] == ["", "IO", "", "IOIO"]
            for h in (21, 36)
        )
        assert marker(books, sites) == 78
    # Exponential of each arm's surprisal at the uniform reference.
    for k, groups in enumerate(results):
        factors = [next(4 // len(g) for g in groups if j in g) for j in range(4)]
        assert factors == (
            [2, 4, 2, 4]
            if k == 0 and seed == "1502"
            else [4] * 4
            if seed == "1502"
            else [2] * 4
        )
    print(seed, masks, "classes", [len(a) for a in results])


def main():
    files = {
        ROOT
        / "books.json.gz": "ed6b86d7d42fce06d3d9d11d01ee29c90c3aa196e8cd88fa9d08a974831853aa",
        LAB
        / "books-202-1500.json.gz": "ca4653a4f5eea697a620b5c4cb48d362b589748ba6ceaf6ab16a17d634c558f8",
    }
    for path, digest in files.items():
        assert sha256(path.read_bytes()).hexdigest() == digest
    layout = R["load"](LAB / "books-202-1500.json.gz")
    sites = {int(h): s for h, s in layout["sites"].items()}
    boundaries = list(KIT["rims"](sites, layout["sink"]))
    load = R["load"](ROOT / "books.json.gz")
    for masks in [(2, 4), (3, 5)]:
        certify(sites, boundaries, load, "1502", masks)
    certify(sites, boundaries, load, "1500", (2, 4))
    for xs in [(1, 2, 3, 4), (1, 4, 5, 8)]:
        w, c = M["weights"](list(map(F, xs)))
        assert c[0] < 0
        assert c[0] == -w[0] * xs[0] / (xs[1] ** 2 - xs[0] ** 2)
    print(
        "Paired words. Closure suffix costs 78. Survey A negative, B zero under transfer."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
