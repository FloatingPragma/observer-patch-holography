"""Unrestricted reciprocal probes from the two listeners on their positive banks."""

from pathlib import Path
from runpy import run_path
from hashlib import sha256
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))


def load(name):
    return json.loads(gzip.decompress((HERE.parent / name).read_bytes()))


def take(width, rulers=False):
    rig = LAB["RIG"]["prepare"](width)
    homes = rig["homes"]
    outer = rig["groups"][-1]
    caller = load("crossing-forecast.json.gz")["selected"][0][0]
    bks = load("books.json.gz")["cases"]
    outer_trials = load("crossing.json.gz")["01"][0]["pulses"]
    roster = {}
    collectors = set()
    detector = LAB["instrument"](rig, roster, collectors)
    rows = {}
    for arm, suffix in (("02", "788144"), ("01", "788032")):
        w = next(u for u in outer if str(u).endswith(suffix))
        a, b, c = homes
        bank, _ = rig["source_bank"](rig["sources"][arm])
        prices = (
            {"original": [rig["price"](bank, home) for home in homes]} if rulers else {}
        )
        if arm == "02":
            for j in range(1, 5):
                old = bank
                for v in outer:
                    bank = rig["fund"](bank, [v])
                assert rig["words"](old, bank) == bks[arm]["exterior"][str(j)]
        else:
            for reference in outer_trials:
                old = bank
                bank = rig["fund"](old, [caller])
                got = rig["words"](old, bank)
                assert {
                    str(u): got[str(u)] for u in outer if str(u) in got
                } == reference
            assert len(outer_trials) == 18
        watch = [a, b, c, w]

        def clocks(x):
            return {
                u: [int(x.credit[rig["loc"](u)]), int(x.debit[rig["loc"](u)])]
                for u in watch
            }

        labels = {}
        for h, bit in ((b, 2), (c, 4)):
            labels[h] = [detector(bank, h, 1, {h: t})[1] for t in (bit, 6 - bit)]
        live = bank
        flights = []
        for j in range(1, 25):
            if rulers:
                if j in (1, 2, 6, 16):
                    prices[str(j)] = [rig["price"](bank, home) for home in homes]
                bank = rig["fund"](bank, [w])
                continue
            clock = clocks(bank)
            marks = {w: 16, b: 2, c: 4}
            _, fresh = detector(bank, w, 1, marks)
            _, swapped = detector(bank, w, 1, {w: 16, b: 4, c: 2})
            live, continuous = detector(live, w, 1, marks if j == 1 else {})
            bank, untagged = detector(bank, w, 1, {})
            assert clocks(bank) == clocks(live)
            flights.append(
                dict(
                    clock=clock,
                    plain=untagged,
                    fresh=fresh,
                    swapped=swapped,
                    live=continuous,
                )
            )
        rows[arm] = (
            prices if rulers else dict(w=w, source_labels=labels, flights=flights)
        )
    if rulers:
        return rows
    return dict(homes=homes, collector=sorted(collectors), roster=roster, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--prices"],
        ["--prices", "--record"],
    ):
        raise SystemExit("Enable assertions.")
    assert (
        sha256((HERE / "RADAR_PLAN.md").read_bytes()).hexdigest()
        == "3172741652b77a420058c1e1948acb8d2c2b5fb17cbadbea21d1d6bf15de374a"
    )
    rulers = "--prices" in sys.argv
    data = take(14, rulers)
    assert data == take(18, rulers)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("prices.json.gz" if rulers else "radar.json.gz")
    if "--record" in sys.argv:
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    if rulers:
        print(
            "Local funded price and paid witnesses at all enrolled landmarks and reference cuts."
        )
        raise SystemExit(0)
    print(
        "Two 24-admission native free trains, both physical collars, fresh and continuous tags and swapped-tag controls."
    )
