"""Reopen one paid station after the identified catch, with and without science."""

import ctypes as ct
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parents[1] / "acquire.py"))
R = run_path(str(HERE.parents[1] / "read.py"))
BASE = F["BASE"]


def measure():
    load = R["load"]
    guide = load(F["GUIDE"] / "level202.json.gz")
    archived = load(HERE.parents[2] / "level202.json.gz")
    free = load(HERE.parents[1] / "books.json.gz")["202"]
    case = archived["settings"]["4/4"]
    mesh = BASE["prepare"](202, placement=1)
    mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
    sites = guide["sites"]
    pockets = [guide["sides"][i][0] for i in (11, 19)]
    active = set(range(31)) | set(pockets)
    stock = np.zeros_like(mesh.stock)
    stock[[sites[i] for i in active]] = 1
    initial = np.zeros_like(mesh.hand)
    initial[sites] = guide["hands"]
    for arm, half in enumerate(
        ([*range(15), pockets[0]], [*range(16, 31), pockets[1]])
    ):
        hands = R["ready_doors"](guide, archived, case, active, arm)
        for u in half:
            initial[sites[u]] = hands[u]
    chart = {}
    pool = {}

    def books(bank, before):
        return [
            [int(u), bank.words(u)[before[u] :].tobytes().hex()]
            for u in np.flatnonzero(bank.credit + bank.debit - before)
        ]

    def quotes(bank, roster):
        out = []
        for u in roster:
            quote = F["assay"](bank, u)
            out.append(
                pool.setdefault(json.dumps(quote, separators=(",", ":")), len(pool))
            )
            for _, words in quote:
                for v, _ in words:
                    chart[v] = [
                        list(map(int, mesh.near[v])),
                        list(map(int, mesh.priority[v])),
                    ]
        return out

    cases = {}
    for side, partner in ((1, 478), (2, 551)):
        initial[551] = side
        ref = free["cases"][f"1/{side}"]
        parents = []
        for has_source in (False, True):
            funded = stock.copy()
            funded[891] += int(has_source)
            b = F["Settlement"](
                replace(mesh, stock=funded, hand=initial.copy())
            ).advance()
            assert books(b, np.zeros_like(b.credit)) == (
                ref["books"] if has_source else []
            )
            parents.append(b)
        for buyer in (626, partner):
            cuts = []
            for b in parents:
                a = BASE["reserve"](b, {buyer: 1})
                BASE["advance_reserved"](a, {buyer: 1}, limit=0)
                start = a.credit + a.debit
                view = F["View"](*(getattr(a, k).ctypes.data for k in F["FIELDS"]))
                cmd = np.array([buyer], dtype=np.int32)
                status = F["native"]().mounted(
                    ct.byref(view),
                    mesh.sink,
                    mesh.bea,
                    a.front.shape[1],
                    cmd.ctypes.data,
                    1,
                )
                assert status in (0, 8)
                first = books(a, start)
                raised = BASE["reserve"](a, {})
                prev = raised.credit + raised.debit
                raised.advance()
                assert raised.settled and not raised.stock[mesh.sink]
                cuts.append(
                    (
                        a,
                        raised,
                        dict(status=status, first=first, rest=books(raised, prev)),
                    )
                )
            roster = {u for u, _ in ref["books"]}
            for _, _, edge in cuts:
                roster |= {u for leg in (edge["first"], edge["rest"]) for u, _ in leg}
            roster = sorted(roster)
            samples = []
            for b, (first, last, entries) in zip(parents, cuts, strict=True):
                samples.append(
                    dict(
                        **entries,
                        prices=[quotes(bank, roster) for bank in (b, first, last)],
                    )
                )
            cases[f"{side}/{buyer}"] = dict(roster=roster, samples=samples)
    return dict(cases=cases, chart=chart, quotes=[json.loads(s) for s in pool])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(measure(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dest.read_bytes())
    print("Verified matched post-capture releases on all four preparations.")
