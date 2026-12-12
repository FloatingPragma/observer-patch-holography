"""Check the native guards and determine all possible opening records at fixed bookings."""

import hashlib
import json
from pathlib import Path
import struct

import numpy as np


def need(ok, what):
    if not ok:
        raise ValueError(what)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def material(archive, run, edges, opening, additions=None):
    kernel = Path(__file__).resolve().parents[3] / "coupled/electric_run.cpp"
    need(digest(kernel) == run["electric_kernel_sha256"], "Kernel identity")
    root = archive / run["run"] / "material"
    if additions is not None:
        need(
            digest(kernel.with_name("coupled_run.cpp")) == run["native_kernel_sha256"],
            "Primary identity",
        )

    def checked(name):
        path = root / name
        need(
            digest(path) == run["files"][run["run"] + "/material/" + name]["sha256"],
            name,
        )
        return path

    def table(name, width, dtype="u1"):
        return np.memmap(
            checked(name), mode="r", dtype=dtype, shape=(run["owners"], width)
        )

    ref = json.loads(checked("electric-summary.json").read_bytes())
    need(
        ref["charge_thirds"] == [0, 1, 1, 1, 0, -3, -3]
        and ref["seed"] == run["seed"]
        and ref["shot"] == 0,
        "Calibration",
    )
    keys = table("keys.u64", 1, "<u8").ravel()
    graph = table("neighbors.u32", 3, "<u4")
    rows = table("rows.u8", 48)
    ports = table("ports.u8", 3)
    core = table("core-mask.u8", 1)
    e = table("electric.i8", 8, "i1")
    look = {x: int(keys.searchsorted(x)) for edge in edges for x in edge}
    sources = []
    for i, (a, b) in enumerate(edges):
        x, y = look[a], look[b]
        need(
            keys[x] == a and keys[y] == b and core[x, 0] == core[y, 0] == 1,
            "Native address",
        )
        (s,) = map(int, np.flatnonzero(graph[x] == y))
        (t,) = map(int, np.flatnonzero(graph[y] == x))
        need(int(e[x, s]) == opening[i] == -int(e[y, t]), "Released opening")
        need((int(rows[x, 7]) >> s) & (int(rows[y, 7]) >> t) & 1, "Unenrolled contact")
        guard = int(rows[x, 4 + s]) >> 4
        need(guard == int(rows[y, 4 + t]) >> 4 and guard in (0, 1), "Guard")
        if guard == 0:
            need(opening[i] == 0, "Quiet change")
            if additions is not None and i in (14, 91):
                target = 0 if i == 14 else 2
                who, peer, slot, opposite = (x, y, s, t) if i == 14 else (y, x, t, s)

                def observed(j):
                    return int(rows[who, 4 + j])

                def rank(j):
                    return int.from_bytes(rows[who, 8 + 2 * j : 10 + 2 * j], "little")

                h = rank(slot)
                prior = [j for j in range(3) if observed(j) >> 4 == 0 and rank(j) < h]
                need(
                    rows[who, 0] == rows[who, 1] == 1
                    and rows[peer, 0] == rows[peer, 1] == 2 - target
                    and h > 0
                    and (observed(slot) & 3) == 1
                    and (observed(slot) >> 2) & 3 == 2 - target
                    and int(rows[peer, 4 + opposite]) == ((2 - target) | 4),
                    "Stability",
                )
                need(
                    int.from_bytes(
                        rows[peer, 8 + 2 * opposite : 10 + 2 * opposite], "little"
                    )
                    == h,
                    "Rank",
                )
                need(
                    all(
                        (observed(j) & 15) == 5 and (observed(j) >> 4) == 0
                        for j in prior
                    ),
                    "Earlier hit",
                )
                need(
                    all(
                        int(rows[u, 4 + j]) >> 4 in (0, 3)
                        for u in (who, peer)
                        for j in range(3)
                    ),
                    "Displaced strict",
                )
                # The two trials commute because neither changed pair
                # has any primary contact with either of the other pair.
                others = (
                    (1597173434, 1597173435) if i == 14 else (1597173337, 1597173342)
                )
                need(
                    all(
                        int(keys[graph[u, j]]) not in others
                        for u in (who, peer)
                        for j in range(3)
                    ),
                    "Cross-contact",
                )
                additions.append(
                    dict(
                        edge=i,
                        owners=[a, b],
                        slots=[s, t],
                        ports=[int(ports[x, s]), int(ports[y, t])],
                        changed=int(keys[who]),
                        target=target,
                        rank=h,
                        prior_single_ranks=[rank(j) for j in prior],
                        before=0,
                        nonzero=-3,
                        original_charge=int(e[who, 5]),
                    )
                )
            continue
        need(
            rows[x, 2] == rows[y, 2] == 2
            and rows[x, 3] == s
            and rows[y, 3] == t
            and sorted([rows[x, 0], rows[y, 0]]) == [0, 2],
            "Strict pair",
        )
        sources.append(
            dict(
                edge=i,
                owners=[a, b],
                slots=[s, t],
                ports=[int(ports[x, s]), int(ports[y, t])],
                before=int(e[x, 5]),
                nonzero=3 if rows[x, 0] == 2 else -3,
                archived=opening[i],
            )
        )
    return sources


def draws(seed, shot, sources):
    for src in sources:
        data = b"reciprocal-seam-electric\0" + struct.pack(
            "<4Q", seed, shot, *src["owners"]
        )
        after = 0 if hashlib.sha256(data).digest()[0] & 1 else -3
        yield after - src["before"]


def witness(seed, sources):
    need(list(draws(seed, 0, sources)) == [x["archived"] for x in sources], "Shot zero")
    seen = {}
    for j in range(10000):
        shot = tuple(draws(seed, j, sources))
        need(
            all(v in (0, x["nonzero"]) for x, v in zip(sources, shot, strict=True)),
            "Unsupported transfer",
        )
        seen.setdefault(shot, j)
        if len(seen) == 2 ** len(sources):
            return seen
    raise ValueError("Missing outcomes")
