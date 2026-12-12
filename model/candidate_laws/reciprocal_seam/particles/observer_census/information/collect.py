"""Count the two directions of each reported comparison exactly once."""

import argparse
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from replay import ARCHIVE, RELEASE, RUN, PIN, check, require, record, digest  # noqa: E402
from census import arrays, NA  # noqa: E402

sys.path.insert(0, str(HERE.parents[2] / "runs"))
from read_selected import packed_blocks  # noqa: E402


def empty(*shape):
    return np.zeros(shape, dtype=np.int64)


def add(tab, *keys):
    flat = np.ravel_multi_index(keys, tab.shape)
    tab += np.bincount(flat, minlength=tab.size).reshape(tab.shape)


def count(root, folder):
    m = check(root, folder)
    require(m["release"] == RELEASE and m["run"] == RUN, "Acquisition")
    n = m["owners"]
    k, peer, back, _, r, core, e = arrays(folder, n)
    load = empty(3, 3)
    initial = empty(3, 5)
    settled = empty(3, 5)
    primary = empty(3, 3, 3, 3)
    booked = empty(9, 9, 9)
    abstentions = boundary = 0
    print("Acquisition hashes checked", flush=True)
    for start in range(0, n, 2**18):
        stop = min(n, start + 2**18)
        sl = slice(start, stop)
        ids = np.arange(start, stop, dtype=np.int64)
        require(
            np.all(k[max(start - 1, 0) : stop - 1] < k[max(start, 1) : stop]),
            "Offset order",
        )
        scope = core[sl] == 1
        add(load, r[sl, 0][scope], r[sl, 1][scope])
        add(initial, r[sl, 0][scope], e[sl, 5][scope] + 3)
        add(settled, r[sl, 1][scope], e[sl, 6][scope] + 3)
        for s in range(3):
            ix = ids[scope]
            near = peer[ix, s]
            require(np.all(near < n), "Open edge")
            internal = core[near] == 1
            boundary += int((~internal).sum())
            chosen = internal & (ix < near)
            a = ix[chosen]
            b = near[chosen]
            t = back[a, s]
            require(np.all((peer[b, t] == a) & (back[b, t] == s)), "Edge mismatch")
            code = r[a, 4 + s]
            rev = r[b, 4 + t]
            x = code & 3
            y = (code >> 2) & 3
            h = code >> 4
            require(
                np.all(((rev & 3) == y) & (((rev >> 2) & 3) == x) & (rev >> 4 == h)),
                "Pair records",
            )
            f = e[a, s]
            g = e[b, t]
            yes = h != 3
            abstentions += int((~yes).sum())
            require(
                np.array_equal(f == NA, ~yes) and np.array_equal(g == NA, ~yes),
                "Missing readings",
            )
            require(
                np.all(f[yes] == -g[yes]) and np.all(f[yes] % 3 == 0), "Reciprocity"
            )
            require(
                np.all(h[yes] == ((x[yes] ^ y[yes]) == 2))
                and np.all((f[yes] == 0) | (h[yes] == 1)),
                "Guard",
            )
            add(primary, x[yes], y[yes], (f[yes] // 3) + 1, (g[yes] // 3) + 1)
        a = ids[scope & (r[sl, 22] == 1)]
        s = r[a, 23]
        b = peer[a, s]
        yes = core[b] == 1
        a = a[yes]
        b = b[yes]
        s = s[yes]
        t = back[a, s]
        require(
            np.all(
                (s == e[a, 7])
                & (t == e[b, 7])
                & (e[a, 3] == -e[b, 3])
                & (e[a, 4] == -e[b, 4])
            ),
            "Booked pair",
        )
        transfer = e[a, 3] - e[a, s]
        returned = e[a, 4] - e[a, s]
        require(
            np.all((transfer == e[b, 6] - e[a, 6]) & (returned == 0)),
            "Booking contrast",
        )
        add(booked, transfer + 4, e[a, 3] + 4, returned + 4)
    print("Pairs checked", flush=True)
    source = root / m["journal"]
    journal_sha = digest(source)
    require(journal_sha == m["files"][m["journal"]]["sha256"], "Journal")
    inlet = empty(4, 3)
    for offsets, v, symbol in packed_blocks(source, m["origin_count"]):
        rows = k.searchsorted(offsets)
        require(
            np.all(
                (k[rows] == offsets) & (core[rows] == 1) & (r[rows, 0] == symbol % 4)
            ),
            "Arrival",
        )
        require(
            np.all(
                (v >= 0)
                & (v <= m["last_exact_version"])
                & ((v == 0) == (symbol // 4 == 3))
            ),
            "Version",
        )
        add(inlet, symbol // 4, symbol % 4)
    return dict(
        run=RUN,
        release=RELEASE,
        manifest_sha256=PIN,
        journal_sha256=journal_sha,
        shot=0,
        load_to_settled=load.tolist(),
        initial_load_charge=initial.tolist(),
        settled_load_charge=settled.tolist(),
        enrolled_load_pair_outward_peer=primary.tolist(),
        booked_transfer_outward_return_delta=booked.tolist(),
        abstentions=abstentions,
        boundary_slots=boundary,
        inlet_load=inlet.tolist(),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--material", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = count(args.archive, args.material or args.archive / RUN / "material")
    record(HERE / "counts.json", result, args.verify)
    print("Checked receipt")
