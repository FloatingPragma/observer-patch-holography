"""A formerly reported, a directly placed, and a locally guided source."""

from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REC = HERE.parent / "shell_balance/marker_flights/bearings/detector/reciprocity"
OLD = run_path(str(REC / "acquire.py"))
LAW = next(p for p in HERE.parents if (p / "SPEC.md").is_file())
pay = run_path(
    str(
        LAW
        / "experiments/particle_identification/propagation/ordinary_front/work/acquire.py"
    )
)["pay"]


def run(width):
    from continuation import reserve, advance_reserved
    from engine import Settlement

    lab = OLD["LAB"]
    rig = lab["RIG"]["prepare"](width)
    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    baseline, _ = rig["source_bank"]([a])
    hand = baseline.hand.copy()
    for h, n in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + n) % 3
    base = Settlement(
        replace(
            baseline.a,
            stock=baseline.stock.copy(),
            hand=hand,
            mask=baseline.mask.copy(),
        )
    ).advance()
    pre = json.loads(gzip.decompress(OLD["PRE"].read_bytes()))
    prior = json.loads(gzip.decompress((REC / "books.json.gz").read_bytes()))
    roster = prior["roster"].copy()
    (emitter,) = (h for h in prior["sources"] if str(h).endswith("19788033"))
    (aperture,) = (
        h for h in roster[str(emitter)]["doors"] if str(h).endswith("19788038")
    )
    devices = [(0, 7), (emitter, aperture)]
    shoot = lab["instrument"](rig, roster, set())

    def fresh(before, after):
        words = OLD["ORIG"]["FRESH"](before, after, mesh)
        for h in words:
            roster[h] = OLD["ROSTER"](mesh, int(h))
        return {h: raw.hex() for h, raw in words.items()}

    def bid(bank, home):
        site = loc(home)
        for n in (0, 1, 2):
            cp = reserve(bank, [site] * n)
            advance_reserved(cp, [site] * n, limit=0)
            ticket = pay(cp, site)
            if ticket is not None:
                return [n, fresh(bank, cp)]
        raise AssertionError("No positive job")

    def issue(bank, home):
        ticket = pay(bank, loc(home))
        assert ticket is not None
        return ticket

    def quotes(bank):
        return [bid(bank, b), bid(bank, c)]

    sources = {"blank": (base, {})}
    placements = {}
    for mode, donor in zip(("B3", "C3"), pre["donors"], strict=True):
        paid, setup = shoot(base, donor, 3, {})
        assert setup == pre["rows"][str(donor)]["budgets"]["3"]["shots"]["plain"]
        net = Counter({donor: 3})
        for h, raw in setup["words"].items():
            net[int(h)] += sum(1 if op % 8 >= 3 else -1 for op in bytes.fromhex(raw))
        assert sum(net.values()) == 3 and all(v in (0, 1) for v in net.values())
        sinks = sorted(k for k, v in net.items() if v)
        grants = [loc(h) for h in sinks]
        direct = reserve(base, grants)
        advance_reserved(direct, grants)
        assert direct.settled and not fresh(base, direct)
        assert np.array_equal(paid.stock, direct.stock)
        sources[mode] = (paid, setup["words"])
        sources[mode + " direct"] = (direct, {})
        placements[mode] = [donor, sinks]
    rows = {}
    for mode, (opening, setup) in sources.items():
        experiments = {}
        for origin, gate in devices:
            io, ig = loc(origin), loc(gate)
            free, trace = shoot(opening, origin, 1, {})
            if mode in prior["rows"]:
                prior_words = prior["rows"][mode]["shots"][str(origin)]["signal"][
                    "words"
                ]
                assert trace["words"] == {
                    h: bytes(x % 8 for x in bytes.fromhex(w)).hex()
                    for h, w in prior_words.items()
                }
            cut = reserve(opening, [io])
            advance_reserved(cut, [io], limit=0)
            wanted = int(opening.credit[io]) + 2
            while cut.credit[io] < wanted:
                assert not cut.settled
                cut.advance(limit=1)
            core = fresh(opening, cut)
            shifts = {}
            reference = None
            for k in range(3):
                test = reserve(cut, [ig] * 3)
                advance_reserved(test, [ig] * 3, limit=0)
                for _ in range(k):
                    issue(test, gate)
                before = quotes(test)
                assert not test.mask[io] & 16
                test.mask[io] |= 16
                marked = issue(test, origin)
                assert marked[1] == str(gate)
                outward = issue(test, gate)
                at = quotes(test)
                for _ in range(2 - k):
                    issue(test, gate)
                for name in ("stock", "hand", "credit", "debit", "sent"):
                    if reference is not None:
                        assert np.array_equal(
                            getattr(reference, name), getattr(test, name)
                        )
                reference = test
                shifts[str(k)] = {
                    "at_issue": before,
                    "after_detect": at,
                    "words": fresh(cut, test),
                    "signal": [marked, outward],
                }
            pilot = 4 if gate == 7 else roster[str(gate)]["doors"][0]
            assert not set(roster[str(pilot)]["doors"]) & {b, c}
            incoming = {}
            reference = None
            for setting in ("early", "late"):
                test = reserve(cut, [loc(pilot)] * 4)
                advance_reserved(test, [loc(pilot)] * 4, limit=0)

                def reference_pulse():
                    for _ in range(3):
                        if issue(test, pilot)[1] == str(gate):
                            return issue(test, gate)
                    raise AssertionError("Pilot missed aperture")

                if setting == "early":
                    reference_pulse()
                before = quotes(test)
                test.mask[io] |= 16
                marked = issue(test, origin)
                assert marked[1] == str(gate)
                outward = issue(test, gate)
                journal = list(test.journal(ig))
                at = quotes(test)
                if setting == "late":
                    reference_pulse()
                for name in ("stock", "hand", "credit", "debit", "sent"):
                    if reference is not None:
                        assert np.array_equal(
                            getattr(reference, name), getattr(test, name)
                        )
                reference = test
                incoming[setting] = {
                    "words": fresh(cut, test),
                    "signal": [marked, outward],
                    "at_issue": before,
                    "after_detect": at,
                    "journal": journal,
                }
            experiments[origin] = {
                "aperture": gate,
                "forecast": bid(opening, gate),
                "pilot": pilot,
                "incoming": incoming,
                "core": core,
                "flight": trace,
                "free_final": quotes(free),
                "mount": shifts,
            }
        rows[mode] = {"setup": setup, "prices": quotes(opening), "tests": experiments}
    return {"sources": [b, c], "placements": placements, "roster": roster, "rows": rows}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = run(14)
    assert run(18) == data
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Two collars reproduce ten unrestricted flights, thirty outgoing settings and twenty incoming controls."
    )
