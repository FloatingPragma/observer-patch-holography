"""Collect reciprocal Level 202 readings before testing membership of a strict footprint."""

import argparse
from collections import Counter
from contextlib import closing
import gzip
import json
import sqlite3
import numpy as np
from replay import HERE, PIN, RUN, RELEASE, check, digest, inputs, record, require

CATALOGUE = "288263d7ac90aeccaa828def34a8ed7deef9c4886a909f983947e0ce71854f86"
NA = -128


def membership(archive, keys):
    """Complete station routes include both repair partners AND any recorded receiver."""
    root = archive / "audits" / (RUN + "-defect-catalogue") / "catalogue"
    path = root / "catalogue.json"
    require(digest(path) == CATALOGUE, "Wrong station catalogue")
    meta = json.loads(path.read_bytes())
    require(meta["source_hashes"]["registry_sha256"] == PIN, "Wrong registry")
    flags = np.zeros(len(keys), np.uint8)
    for bit, ref, sql in [
        (1, meta["routes"]["l202"], "SELECT station FROM stations ORDER BY station"),
        (2, meta["unmapped"], "SELECT station_offset FROM unlinked_formed_halves"),
    ]:
        p = root / ref["file"]
        require(digest(p) == ref["compressed_sha256"], "Bad station file")
        with closing(sqlite3.connect(":memory:")) as db:
            data = gzip.decompress(p.read_bytes())
            from hashlib import sha256

            require(sha256(data).hexdigest() == ref["sha256"], "Bad station database")
            db.deserialize(data)
            cur = db.execute(sql)
            while batch := cur.fetchmany(2**18):
                offsets = np.array(batch, dtype="<u8").ravel()
                ids = keys.searchsorted(offsets)
                require(np.all(keys[ids] == offsets), "Catalogue address outside chart")
                flags[ids] |= bit
    return flags


def block_array(folder, n, name, kind, width=1):
    return np.memmap(
        folder / name, mode="r", dtype=kind, shape=(n, width) if width > 1 else (n,)
    )


def arrays(folder, n):
    return tuple(
        block_array(folder, n, *s)
        for s in [
            ("keys.u64", "<u8"),
            ("neighbors.u32", "<u4", 3),
            ("reverse.u8", "u1", 3),
            ("ports.u8", "u1", 3),
            ("rows.u8", "u1", 48),
            ("core-mask.u8", "u1"),
            ("electric.i8", "i1", 8),
        ]
    )


def validate(
    primary, other, out, peer_out, back, peer_back, q, peer_q, slot, peer_slot
):
    require(np.all((primary != NA) & (other == -primary)), "Primary sign")
    require(np.all((slot >= 0) & (slot < 3) & (slot == peer_slot)), "Booking slot")
    require(
        np.all((out != NA) & (peer_out == -out) & (out - primary == peer_q - q)),
        "Exchange",
    )
    require(np.all((back == primary) & (peer_back == other)), "Inverse")


def census(archive, folder, m):
    n = m["owners"]
    keys, peer, reverse, port, stock, core, e = arrays(folder, n)
    reported = int(core.sum())
    require(reported == m["reporting_owners"] and np.max(core) == 1, "Reporting scope")
    # Indexed status is joined after defining each trigger on records.
    flags = membership(archive, keys)
    examples = {}
    primary = Counter()
    booked = Counter()
    edge = Counter()
    trials = np.zeros(157, dtype=np.int64)
    terminal = np.zeros(9, dtype=np.int64)
    hist = np.zeros((4, 9), dtype=np.int64)

    def endpoint(x, s):
        return dict(
            row=int(x),
            offset=int(keys[x]),
            slot=int(s),
            port=int(port[x, s]),
            initial=int(e[x, 5]),
            settled=int(e[x, 6]),
            primary=int(e[x, s]),
            outward=int(e[x, 3]) if e[x, 7] == s else None,
            returned=int(e[x, 4]) if e[x, 7] == s else None,
            formed=bool(stock[x, 2] == 2),
        )

    def example(key, x, s):
        if key in examples or x is None:
            return
        y, t = peer[x, s], reverse[x, s]
        examples[key] = dict(a=endpoint(x, s), b=endpoint(y, t))

    for start in range(0, n, 2**18):
        sl = slice(start, min(start + 2**18, n))
        r, q = stock[sl], e[sl]
        scope = core[sl] == 1
        require(np.all(~scope | (r[:, 47] == 1)), "Dependency certificate")
        terminal += np.bincount(r[scope, 22], minlength=9)
        trials += np.bincount(r[scope & (r[:, 22] == 1), 29], minlength=157)
        has = q[:, 7] != NA
        incoming = r[:, 37:40] != 255
        require(
            np.all(has == ((r[:, 22] == 1) | incoming.any(axis=1)))
            and np.all(incoming.sum(axis=1) + (r[:, 22] == 1) == has),
            "Endpoint not exclusive",
        )
        require(
            np.all(has == ((q[:, 3] != NA) & (q[:, 4] != NA)))
            and np.all(has | ((q[:, 3] == NA) & (q[:, 4] == NA))),
            "Unpaired exchange readings",
        )
        formed = r[:, 2] == 2
        require(
            np.all(~scope | (((r[:, 4:7] >> 4) == 1).sum(axis=1) == formed)),
            "Strict coverage",
        )
        require(
            np.all(~(scope & formed) | (flags[sl] != 0)), "Unindexed formation owner"
        )
        require(
            np.all(
                np.where(q[:, :3] == NA, 0, q[:, :3]).sum(axis=1) == q[:, 6] - q[:, 5]
            ),
            "Primary balance",
        )
        for s in range(3):
            # Both-end comparisons count once. Exposure to a buffer is only a local receipt.
            j = peer[sl, s]
            require(np.all(~scope | (j < n)), "Open slot in core")
            partner = core[np.minimum(j, n - 1)] == 1
            status = r[:, 4 + s] >> 4
            require(np.all(~scope | ((status == 3) == (q[:, s] == NA))), "Abstention")
            require(
                np.all(~scope | (q[:, s] == NA) | (q[:, s] == 0) | (status == 1)),
                "Unexplained transfer",
            )
            require(
                np.all(
                    ~(scope & (status == 1))
                    | ((r[:, 3] == s) & (r[:, 0] != r[:, 1]) & (r[:, 1] == 1))
                ),
                "Nonpersistent strict guard",
            )
            edge["primary_slots"] += int(np.sum(scope & ~partner))
            edge["strict_slots"] += int(np.sum(scope & ~partner & (status == 1)))
            edge["booked_slots"] += int(np.sum(scope & ~partner & (q[:, 7] == s)))
            edge["moving_booked_slots"] += int(
                np.sum(scope & ~partner & (q[:, 7] == s) & (q[:, 3] != q[:, s]))
            )
            ix = np.flatnonzero(
                scope & partner & (j > np.arange(start, start + len(j)))
            )
            a = ix + start
            b = j[ix]
            t = reverse[a, s]
            require(np.all((peer[b, t] == a) & (reverse[b, t] == s)), "Broken gateway")
            f = q[ix, s]
            g = e[b, t]
            h = status[ix]
            require(
                np.all((h == stock[b, 4 + t] >> 4) & np.isin(h, [0, 1, 3])),
                "Guard mismatch",
            )
            require(
                np.all(np.where(h == 3, (f == NA) & (g == NA), f == -g)),
                "Primary copies",
            )
            changed = (f != NA) & (f != 0)
            strict = h == 1
            require(
                np.all(
                    ~strict
                    | (
                        (r[ix, 0] + stock[b, 0] == 2)
                        & (r[ix, 0] != stock[b, 0])
                        & np.isin(f, [-3, 0, 3])
                    )
                ),
                "Load contrast",
            )
            for name, mask in [
                ("strict", strict),
                ("moving", changed),
                ("quiet", h == 0),
                ("abstained", h == 3),
                ("strict_boundary", strict & ((flags[a] & 2) != 0)),
            ]:
                primary[name] += int(mask.sum())
            for name, mask in [
                ("primary_moving", changed),
                ("primary_zero", strict & ~changed),
                ("quiet", h == 0),
            ]:
                if name not in examples:
                    hit = np.flatnonzero(mask & (e[a, 7] != s))
                    if len(hit):
                        example(name, a[hit[0]], s)
            # Trigger on reciprocal electric slots before reading payload or catalogue.
            hit = q[ix, 7] == s
            require(np.all(hit == (e[b, 7] == t)), "One-ended booking")
            aa = a[hit]
            bb = b[hit]
            swapped = stock[bb, 22] == 1
            x = np.where(swapped, bb, aa)
            y = np.where(swapped, aa, bb)
            u = e[x, 7]
            v = e[y, 7]
            require(
                np.all(
                    (stock[x, 22] == 1)
                    & (stock[y, 22] != 1)
                    & (stock[x, 23] == u)
                    & (peer[x, u] == y)
                ),
                "Bad issuer",
            )
            validate(
                e[x, u],
                e[y, v],
                e[x, 3],
                e[y, 3],
                e[x, 4],
                e[y, 4],
                e[x, 6],
                e[y, 6],
                v,
                reverse[x, u],
            )
            delta = e[x, 3] - e[x, u]
            changed = delta != 0
            ix_formed = stock[x, 2] == 2
            expected = np.where(
                ix_formed,
                16 + 2 * (stock[x, 35] & 1) + (stock[x, 36] & 1),
                8 + 2 * stock[x, 31] + stock[x, 32],
            )
            require(
                np.all(
                    (stock[y, 37 + v] == expected)
                    & (stock[x, 25] == port[x, u])
                    & (stock[x, 26] == port[y, v])
                ),
                "Material copy",
            )
            neither = ~ix_formed & (stock[y, 2] != 2)
            both_single = neither & (stock[y, 2] == 1)
            missing = (flags[x] == 0) & (flags[y] == 0)
            same = ix_formed & (stock[x, 3] == u)
            require(
                np.all((stock[y, 2] == 2) == same) and np.all(neither == ~ix_formed),
                "Protected partner",
            )
            for name, mask in [
                ("total", u >= 0),
                ("moving", changed),
                ("neither_formed", neither),
                ("neither_moving", neither & changed),
                ("no_station", missing),
                ("no_station_moving", missing & changed),
                ("held_singles", both_single),
                ("held_singles_equal", both_single & ~changed),
                ("original_partner", same),
                ("formed_third", ix_formed & ~same),
                ("formed_third_complete", ix_formed & ~same & ((flags[x] & 2) == 0)),
                ("outward_nonzero", e[x, 3] != 0),
                ("outward_false_positive", (e[x, 3] != 0) & ~changed),
                ("outward_false_negative", (e[x, 3] == 0) & changed),
                ("final_only", e[x, 4] != e[x, u]),
            ]:
                booked[name] += int(mask.sum())
            kind = np.where(
                ix_formed, np.where(same, 3, 2), np.where(both_single, 0, 1)
            )
            hist += np.bincount(kind * 9 + delta + 4, minlength=36).reshape(4, 9)
            for key, mask in [("idle_moving", changed), ("idle_equal", ~changed)]:
                if key not in examples:
                    found = np.flatnonzero(mask & missing & both_single)
                    if len(found):
                        i = found[0]
                        example(key, x[i], u[i])
        if start % (2**24) == 0:
            print("read", start, flush=True)
    require(
        2 * (primary["strict"] + primary["quiet"] + primary["abstained"])
        + edge["primary_slots"]
        == 3 * reported,
        "Unclassified gateway",
    )
    require(
        2 * primary["strict"] + edge["strict_slots"] == 8019941
        and primary["strict"] - primary["strict_boundary"] == 4007686,
        "Birth inventory",
    )
    require(
        booked["formed_third_complete"] == 514581
        and booked["final_only"] == 0
        and len(examples) == 5,
        "Detector controls",
    )
    return dict(
        schema="oph.observer-census.v1",
        run=RUN,
        release=RELEASE,
        manifest_sha256=PIN,
        shot=0,
        reporting=reported,
        catalogue_sha256=CATALOGUE,
        primary=dict(primary),
        booked=dict(booked),
        one_reporting_end=dict(edge),
        terminal_status=terminal.tolist(),
        acquired_trial_counts=trials.tolist(),
        signed_change_from_minus4_to_plus4=dict(
            zip(
                [
                    "held_to_held",
                    "held_to_nonsingle",
                    "formed_to_third",
                    "formed_to_partner",
                ],
                hist.tolist(),
            )
        ),
        examples=examples,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    inputs(p)
    args = p.parse_args()
    folder = args.material or args.archive / RUN / "material"
    m = check(args.archive, folder)
    obj = census(args.archive, folder, m)
    record(HERE / "observer-census.json", obj, args.verify)
    print(obj["primary"], obj["booked"], obj["one_reporting_end"])
