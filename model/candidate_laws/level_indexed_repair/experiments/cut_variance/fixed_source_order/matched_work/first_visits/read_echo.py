"""Verify the selected gate, all held prices and both ends of each timed echo."""

import argparse
from dataclasses import asdict
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[2]
sys.path.insert(0, str(CUT))
from fixed_source_order.check import after_source, comparison, meter, transfers  # noqa: E402
from fixed_source_order.matched_work.service_prices import compare, decode  # noqa: E402


def verify():
    inputs = json.loads(gzip.decompress((HERE / "echo-books.json.gz").read_bytes()))
    expected = json.loads((HERE / "readings.json").read_bytes())[
        "firstContrastingHolder"
    ]
    assert expected == [inputs["holder"], inputs["seed"]]
    holder, seed = expected
    data = json.loads(
        gzip.decompress((CUT / "fixed_source_order/books.json.gz").read_bytes())
    )[seed]
    sites = {int(h): st for h, st in data["sites"].items()}
    arms = [inputs["arms"][k] for k in ("4", "6")]
    codes = [decode(a["source"]) for a in arms]
    states, exits, diff = compare(data, codes, ((4, 6), (4, 6)))
    assert exits[0] == exits[1] and len(exits[0]) == 1
    assert not diff["stock"] and diff["hand"]
    for s in states:
        assert {h: r.stock - 1 for h, r in s.items() if r.stock > 1} == {holder: 1}
    hands = sorted(h for h in sites if states[0][h].hand != states[1][h].hand)
    read_homes = sorted({holder, 1, 45, 66, hands[0]})
    out = dict(
        seed=seed,
        holder=holder,
        differences=diff,
        boundaryTicket=exits[0][0],
        differentReadyDoors=hands,
        observedHomes={
            h: dict(near=sites[h]["near"], readings=[asdict(st[h]) for st in states])
            for h in read_homes
        },
        echoes={},
        firstPayerDifference={},
    )
    states = [after_source(sites, c) for c in codes]
    out["nextOrdinaryPayment"] = {}
    for key, prefix, state in zip(("4", "6"), codes, states, strict=True):
        whole = decode(data["arms"][key]["source"])
        assert all(whole[h].startswith(w) for h, w in prefix.items())
        remaining = {h: w[len(prefix.get(h, b"")) :] for h, w in whole.items()}
        side = remaining[holder][0] & 7
        assert side == state[holder]["hand"]
        peer = sites[holder]["near"][side]
        ticket = transfers(remaining, state, holder, peer)[0]
        assert ticket[1] == state[holder]["credit"] + state[holder]["debit"] + 1
        assert ticket[3] == state[peer]["credit"] + state[peer]["debit"] + 1
        out["nextOrdinaryPayment"][key] = dict(to=peer, ticket=ticket)
    for d in ("0", "3"):
        raw = [a["echoes"][d] for a in arms]
        out["echoes"][d] = [meter(st, r) for st, r in zip(states, raw, strict=True)]
        out["firstPayerDifference"][d] = {
            h: comparison(states[0], raw[0], states[1], raw[1], h) for h in (45, 66)
        }
        print(seed, holder, d, [(e["elapsed"], e["wait"]) for e in out["echoes"][d]])
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    result = json.dumps(verify(), indent=2, sort_keys=True) + "\n"
    out = HERE / "echo-readings.json"
    if args.record:
        out.write_text(result)
    else:
        assert out.read_text() == result
