"""Directly fund the receiver before its enrolled receive-only half and compare paid work."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent


def native(phase):
    survey = run_path(str(phase.parents[3] / "acquire.py"))
    rig = survey["rig"]
    reserve = survey["radial"]["reserve"]
    route = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/10/annulus")
    prior = phase / "shell_flux/retained/ordinary"
    setup = run_path(str(prior / "acquire.py"))
    price = setup["prices"]
    with gzip.open(prior / "books.json.gz", "rt") as f:
        old = json.load(f)
    output = {}
    for arm, m, parent, *_ in survey["prefix"]["prepared_frames"]():
        if arm != "annulus" or m not in (10, 11):
            continue
        opening = reserve(parent, {4: 1})
        rig["take"](opening, {4: 1}, limit=0)
        survey["move"](opening, {4: 1}, stop=24, ring=route)
        assert int(opening.credit[24]) == 2382
        for pilot in (0, 1):
            enrolled = old[str(m)][f"firstDifference/{pilot}"]
            banks = {}
            for source in (0, 1):
                funds = {h: n for h, n in ((24, source), (97, pilot)) if n}
                base = reserve(opening, funds)
                rig["take"](base, funds, limit=0)
                rig["take"](base, {}, limit=enrolled["setupHalfIndex"] - 1)
                assert base.progress[0] % 2 == 0
                assert np.all(base.mask[base.a.active] == 31)
                for h, (c, d) in enrolled["before"].items():
                    assert (int(base.credit[int(h)]), int(base.debit[int(h)])) == (c, d)
                for direct in (0, 1):
                    grant = {11: 1} if direct else {}
                    b = reserve(base, grant)
                    start = rig["point"](b)
                    rig["take"](b, grant, limit=0)
                    assert rig["since"](b, start) == {}
                    if direct:
                        assert b.funding_log[11, int(start[11])][-1] == 1
                    peers = list(map(int, b.priority[11]))
                    assert peers == [24, 22, 2]
                    origins = {
                        h: dict(
                            credit=int(b.credit[h]),
                            page=int(start[h]),
                            sent=b.sent[h].tolist(),
                            near=b.near[h].tolist(),
                            priority=b.priority[h].tolist(),
                        )
                        for h in {11, *peers}
                    }
                    before = {h: price(b, h, reserve, rig) for h in (24, 11)}
                    rig["take"](b, {}, limit=1)
                    science = rig["since"](b, start)
                    assert {
                        str(h): science.get(str(h), "") for h in (11, 24)
                    } == enrolled["windows"][source]
                    after = {h: price(b, h, reserve, rig) for h in (24, 11)}
                    stocks = b.stock.copy()
                    first = rig["point"](b)
                    rig["take"](b, {}, limit=1)
                    following = rig["since"](b, first)
                    banks[source, direct] = (stocks, science, following, after)
                    active = {h: science.get(str(h), "") for h in origins}
                    output[f"{m}/{pilot}/{source}/{direct}"] = dict(
                        diagnosedWorkBefore=before,
                        diagnosedWorkAfter=after,
                        receivingBooks=active,
                        origins=origins,
                        followingAt11=following.get("11", ""),
                        directFundingPage=int(start[11]) if direct else None,
                    )
            for s in (0, 1):
                assert banks[s, 0][1] == banks[s, 1][1]
            real, fake = banks[1, 0], banks[0, 1]
            assert np.array_equal(real[0], fake[0])
            # Newly paid local work at 11 and its neighbouring receivers agrees, as does
            # the next ordinary service across the entire live bank after the deposit.
            assert real[3][11] == fake[3][11] and real[2] == fake[2]
            print(m, pilot, "verified four continuing-bank histories", flush=True)
        if m == 11:
            break
    assert len(output) == 16
    return output


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--phase", type=Path)
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Run with assertions.")
    phase = a.phase or next(p for p in HERE.parents if p.name == "phase")
    raw = json.dumps(
        native(phase.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    dest = HERE / "books.json.gz"
    if a.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dest.read_bytes())
