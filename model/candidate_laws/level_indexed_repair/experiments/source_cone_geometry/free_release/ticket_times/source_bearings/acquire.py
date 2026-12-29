"""Supply the single missing work donor, with one more bilateral witness at 7."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
SHELL = HERE.parents[1] / "ow26_closure/retained_source/shell_balance"
RANGE = (
    SHELL / "wake/reporter/prepaid/exterior/stationary/circuit/held/radar/release_range"
)
DETECT = SHELL / "marker_flights/bearings/detector"
RIG = run_path(str(RANGE / "acquire.py"))
D = run_path(str(DETECT / "read.py"))
load = run_path(str(RANGE / "read.py"))["load"]
ARMS = (("B3", 0), ("B3", 115), ("B3", 23), ("C3", 0), ("blank", 0))


def capture(width, *, entire_panel=False):
    from engine import Settlement
    from continuation import reserve, advance_reserved

    lab = RIG["LAB"]
    radar = RIG["RADAR"]
    carriers = RIG["CARRIER"]
    rig = lab["RIG"]["prepare"](width)
    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for h, n in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + n) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hand, mask=base.mask.copy())
    ).advance()
    older = load(RANGE / "books.json.gz")
    detector = load(DETECT / "books.json.gz")
    assert older["sources"] == detector["homes"] == [b, c]
    chart = dict(older["roster"])
    assert "2" in chart and "7" not in chart and 2 not in older["members"]
    chart["7"] = radar["ROSTER"](mesh, 7)
    payers = older["members"] if entire_panel else (b, c, 30)
    needed = {2, *payers}
    watched = sorted(
        needed | {v for h in needed for v in chart[str(h)]["doors"] if v is not None}
    )
    assert all(str(h) in chart for h in watched)

    def pay(parent, h, count, limit=-1):
        grant = [] if not count else [loc(h)] * count
        bank = reserve(parent, grant)
        advance_reserved(bank, grant, limit=limit)
        return bank

    def words(before, after):
        return {
            h: t.hex()
            for h, t in radar["PRIORITY"]["FRESH"](before, after, mesh).items()
        }

    def extract(before, after, sites):
        return {
            str(h): after.words(loc(int(h)))[
                int(before.credit[loc(int(h))] + before.debit[loc(int(h))]) :
            ]
            .tobytes()
            .hex()
            for h in sites
        }

    def strip(tape):
        return {str(h): [v % 8 for v in bytes.fromhex(w)] for h, w in tape.items()}

    rows = {}
    for arm, guide in ARMS:
        parent = carriers["rows"][arm]
        previous = parent["modes"]["route"]
        donor = parent["donor"]
        n = 0 if arm == "blank" else 3
        budget = [loc(donor)] * n
        source = reserve(base, budget)
        source.mask[loc(donor)] = 1
        for h in (b, c):
            source.mask[loc(h)] = 2
        for h in carriers["guards"]:
            source.mask[loc(h)] |= 4
        advance_reserved(source, budget)
        formation = previous["formation"]
        assert words(base, source) == {
            h: formation["cut"].get(h, "") + formation["rest"].get(h, "")
            for h in formation["cut"].keys() | formation["rest"].keys()
        }
        if guide:
            prepared = pay(source, guide, 1)
            previous = previous["guides"][str(guide)]
            assert words(source, prepared) == previous["words"]
        else:
            prepared = source
        phase = detector["rows"][arm]["trials"][str(guide) if guide else "None"]
        pub = phase["probes"]["20"]["signal"]
        funded = reserve(prepared, [loc(20)])
        funded.mask[loc(20)] |= 16
        advance_reserved(funded, [loc(20)], limit=0)
        full = pay(funded, None, 0)
        pure = words(prepared, full)
        assert pure == previous["arms"]["20"]["words"]
        assert strip(pure) == strip(pub["words"])
        ray = D["flight"](20, pub, detector["roster"], [])
        cuts = {0} | {i for i, (_, v, _) in enumerate(ray, 1) if v in (b, c)}
        old = older["rows"][f"{arm}/{guide}/20"][0]["survey"]
        frames = {}
        for step in sorted(cuts):
            if step:
                while int(funded.debit.sum() - prepared.debit.sum()) < step:
                    assert not funded.settled
                    funded.advance(limit=1)
                assert int(funded.debit.sum() - prepared.debit.sum()) == step
            quiet = pay(funded, None, 0)
            assert quiet.settled
            assert words(prepared, quiet) == pure
            observed = {
                "local": {
                    str(h): [
                        int(f[loc(h)])
                        for f in (funded.hand, funded.credit, funded.debit)
                    ]
                    for h in watched
                },
                "blank": extract(funded, quiet, watched),
                "centre": {},
            }
            if step == 0:
                assert extract(funded, quiet, old["local"]) == old["blank"]
                assert all(
                    observed["local"][k] == old["local"][k]
                    for k in old["local"]
                    if k in observed["local"]
                )
                observed["missing7"] = {}
            for amount in (24, 96):
                bought = pay(funded, 2, amount)
                assert bought.settled
                observed["centre"][amount] = extract(funded, bought, watched)
                if step == 0:
                    extra = {}
                    for payer in payers:
                        repeated = pay(funded, payer, amount)
                        assert repeated.settled
                        assert (
                            extract(funded, repeated, old["local"])
                            == old["columns"][str(amount)][str(payer)]
                        )
                        extra[payer] = extract(funded, repeated, [7])["7"]
                    observed["missing7"][amount] = extra
            frames[str(step)] = observed
        rows[f"{arm}/{guide}"] = dict(cuts=frames)
    return dict(
        roster={str(h): chart[str(h)] for h in watched}, sources=[b, c], rows=rows
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = capture(14)
    assert capture(18) == data
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    f = HERE / "books.json.gz"
    if sys.argv[1:]:
        with f.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(f.read_bytes()) == raw
    print(
        "Both bounded collars reproduce all earlier columns, missing reciprocal books and the new centre funding."
    )
