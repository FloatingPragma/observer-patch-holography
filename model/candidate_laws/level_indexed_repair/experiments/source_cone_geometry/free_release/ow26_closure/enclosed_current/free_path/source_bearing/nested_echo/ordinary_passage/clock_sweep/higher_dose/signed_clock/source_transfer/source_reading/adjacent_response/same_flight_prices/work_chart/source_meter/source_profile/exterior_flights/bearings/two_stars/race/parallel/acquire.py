"""Time two responses at 35 on matched ordinary and passively registered copies."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "acquire.py"))
A, S, step = M["A"], M["S"], M["step"]


PEERS = (18, 52, 56, 0)


def openings(registration, swapped):
    # Swap whole homes with 0, including the two earlier purchases at 18 and 0.
    a = A["prepare"](202, seed=1477)
    anchor = registration or 0
    peer = a.bea if registration is None else 35
    idx = np.arange(a.sink + 1, dtype=np.int32)
    idx[[0, 1, anchor, anchor + 1]] = [anchor, anchor + 1, 0, 1]
    stock = np.zeros_like(a.stock)
    stock[list(A["layers"](a))] = 1
    names = a.names.copy()
    names[0], names[anchor // 2] = names[anchor // 2], names[0]
    priority = a.priority[idx]
    if swapped == 1:
        priority[35, [0, 1]] = priority[35, [1, 0]]
    if swapped == 2:
        priority[idx[18], [1, 2]] = priority[idx[18], [2, 1]]
    mesh = replace(
        a,
        names=names,
        bea=peer,
        sources=[int(idx[u]) for u in a.sources],
        near=idx[a.near[idx]],
        priority=np.where(priority < 0, -1, idx[priority]),
        stock=stock[idx],
        mask=np.zeros_like(a.mask),
        hand=a.hand[idx],
        active=a.active[idx],
    )
    quiet = A["Settlement"](mesh).advance()
    for rev in (False, True):
        start, _ = S["E"]["shot"](quiet, int(idx[5]), 97, reverse=rev)
        u, v = int(idx[9]), int(idx[18])
        mid = A["reserve"](start, {u: 1, v: 1})
        step(mid, [u], limit=0)
        while mid.credit[v] == start.credit[v]:
            assert not mid.settled
            step(mid, limit=1, reverse=rev)
        step(mid, [v], reverse=rev)
        opened, _ = S["E"]["shot"](mid, anchor, 1, reverse=rev)
        design = S["P"]["DESIGN"]
        for case in design["CASES"]:
            funds = {
                int(idx[u]): n
                for u, n in zip((5, 12, 25, 35, 27), case, strict=True)
                if n
            }
            src, _, _ = S["E"]["spend"](opened, funds, rev)
            yield idx, rev, design["FLIGHTS"]["label"](case), src


def trial(copies, rev, mode):
    main = copies[0][1]
    start = main.credit + main.debit
    launch = 52 if mode.startswith("52") else 35
    plan = mode.removeprefix("52")
    extra = {"solo": 0, "late": 1, "twin": 1, "burst": 3}[plan]
    trigger = 37 + (launch == 52)
    forks = M["fork"](copies, [launch] + [35] * extra)
    for idx, r in forks:
        step(r, [int(idx[launch])], limit=0, reverse=rev)
        while r.credit[35] < trigger:
            assert not r.settled
            step(r, limit=1, reverse=rev)
        assert (r.credit[35], r.debit[35], r.stock[35]) == (trigger, 37, 2)
        if plan == "late":
            while r.debit[35] < 38:
                assert not r.settled
                step(r, limit=1, reverse=rev)
            assert r.credit[35] == trigger
        if extra:
            step(r, [35] * extra, limit=0, reverse=rev)
        step(r, reverse=rev)
        assert r.settled and not r.remaining
    M["compare"](forks)
    b = forks[0][1]
    words = S["P"]["suffix"](b, start)
    reports = {}
    for h, (idx, r) in zip(PEERS, forks[1:], strict=True):
        for i, u in enumerate([h, 35]):
            reports[f"{h}/{u}"] = r.front[i, : b.credit[u]].tolist()
    funds = [
        [int(u), int(n), list(map(int, v))]
        for (u, n), v in sorted(b.funding_log.items())
        if u in (35, 52) and n >= int(start[u])
    ]
    return words, reports, funds


def collect():
    panels = {}
    for swapped in (0, 1, 2):
        plans = (
            ["solo", "twin", "late", "52solo", "52twin", "52late"]
            if swapped != 2
            else ["solo"]
        )
        if swapped != 1:
            plans.append("burst")
        sources = [openings(h, swapped) for h in (None, *PEERS)]
        for views in zip(*sources, strict=True):
            _, rev, label, main = views[0]
            assert all((order, key) == (rev, label) for _, order, key, _ in views)
            copies = [(idx, b) for idx, _, _, b in views]
            M["compare"](copies)
            prefix = {
                str(u): main.words(int(u)).tobytes().hex()
                for u in np.flatnonzero(main.credit + main.debit)
            }
            rows = {m: trial(copies, rev, m) for m in plans}
            homes = {int(u) for w, _, _ in rows.values() for u in w}
            roster = {
                str(u): [main.a.near[u].tolist(), main.a.priority[u].tolist()]
                for u in homes
            }
            funding = [
                [int(u), int(k), list(map(int, v))]
                for (u, k), v in sorted(main.funding_log.items())
            ]
            item = prefix, roster, rows, funding
            key = label + "/" + str(int(swapped))
            assert panels.setdefault(key, item) == item
            print(
                key,
                rev,
                [
                    (m, "".join(map(str, bytes.fromhex(w["35"])))[:14])
                    for m, (w, _, _) in rows.items()
                ],
                flush=True,
            )
    assert len(panels) == 9
    return json.dumps(panels, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record saves one archive.")
    raw = collect()
    path = HERE / "echoes.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
