"""Report two source cut readings to 43 on fresh copies of the same original clearing."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
regions = run_path(str(HERE / "regions.py"))
prefix = run_path(str(HERE.parents[2] / "prefixes.py"))
rig, radial = prefix["rig"], prefix["radial"]
POWER = 900


def contributions(bank, opening, endpoint, path, sites):
    gross = {}
    for h in path:
        out, inc = 0, 0
        for w in bank.words(h)[opening[h] : endpoint[h]]:
            side = int(w) & 7
            if side < 3:
                out += sites[h]["near"][side] not in path
            else:
                inc += sites[h]["priority"][side - 3] not in path
        gross[h] = (out, inc)
    return gross


def deliver(bank, path, sites, gross):
    parent, order = regions["tree"](path)
    root = regions["ROOT"]
    children = {h: {v for v, p in parent.items() if p == h} for h in path}
    clips, sums, marks = [], [], []
    for j in (0, 1):
        mark = rig["point"](bank)
        rig["take"](bank, {h: POWER for h in path}, limit=0)
        for h in path:
            assert bank.funding_log[h, int(mark[h])][-1] == POWER
        marks.append([int(bank.credit[root]), int(mark[root])])
        for h in order:
            # Each child reports through a different incoming door of its parent.
            # A complete three-door turn supplies one receipt on that door.
            child_slots = {3 + sites[h]["priority"].index(v) for v in children[h]}
            from_children = sum(
                int(w) & 7 in child_slots for w in bank.words(h)[mark[h] :]
            )
            subtotal = 1 + gross[h][j] + from_children
            if h == root:
                sums.append(subtotal)
            else:
                assert subtotal * 3 <= POWER
                rig["pay"](bank, array("i", [h]) * (3 * subtotal))
        clips.append(rig["since"](bank, mark))
    end = rig["point"](bank)
    rig["take"](bank, {h: 1 for h in path}, limit=0)
    assert bank.funding_log[root, int(end[root])][-1] == 1
    marks.append([int(bank.credit[root]), int(end[root])])
    return dict(frames=clips, rootTotals=sums, rootMarks=marks)


def observe(base, opening, sites, swap):
    paths = [regions["region"](sites, target) for target in (4, 6)]
    # Last question is whether 2, rather than its partner 9, was funded.
    paths.append(paths[0][: paths[0].index(43) + 1])
    power = {
        h: 5 + sum(2 * POWER + 1 for path in paths if h in path)
        for h in set().union(*paths)
    }
    bank = radial["reserve"](base, power)
    endpoint = rig["point"](bank)
    rig["take"](bank, {h: 5 for h in power}, limit=0)
    for h in power:
        assert bank.funding_log[h, int(endpoint[h])][-1] == 5
    reports = {}
    for name, path in zip(("4", "6", "tag"), paths, strict=True):
        if name == "tag":
            funded = sum(
                1 if int(w) & 7 < 3 else -1
                for w in bank.words(2)[opening[2] : endpoint[2]]
            )
            assert funded in (0, 1)
            # A constant tag on the sham uses exactly the same two-frame load.
            bit = 0 if swap else funded
            local = {h: (0, 0) for h in path}
            local[2] = (bit, 1 - bit)
        else:
            local = contributions(bank, opening, endpoint, path, sites)
            if swap:
                local = {h: (inc, out) for h, (out, inc) in local.items()}
        reports[name] = deliver(bank, path, sites, local)
    return reports


def run():
    cold = radial["Settlement"](
        radial["prepare"](202, seed=1500, stock=4, reverse_priority=True)
    ).advance()
    opening = rig["point"](cold)
    book = {}
    for key, sites, _, _, prior, _, _ in rig["cases"]():
        seed, m, arm = key.split("/")
        if seed != "1500" or arm != "baseline":
            continue
        m = int(m)
        base = radial["settle"](
            cold,
            [pair[(m >> i) & 1] for i, pair in enumerate(radial["switches"](cold))],
        )
        assert rig["since"](base, opening) == prior
        for swap in (0, 1):
            book[f"{m}/{swap}"] = observe(base, opening, sites, swap)
        if m == 0:
            book["blank/0"] = observe(cold, opening, sites, 0)
    assert len(book) == 33
    return book


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    encoded = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "regional-books.json.gz"
    if args.record:
        dst.write_bytes(gzip.compress(encoded, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == encoded
    print(
        "Verified the two cut sums and donor-2 tag on 33 continuous local timelines at observer 43."
    )
