"""Make four independent one-door issues on the same source bank."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
native = run_path(str(HERE / "acquire_mid.py"))
radial, cohort = native["radial"], native["cohort"]
doors = (13, 41, 43, 89)


def run(fresh, patterns=False):
    fresh_sources = {}
    fresh_early = {}
    out = {}
    library = (
        radial["CUT"].parent
        / "transverse_survey/reciprocal_beams/boundary_range/free_return/source_records.py"
    )
    get_source = run_path(str(library))["source_archive"]
    train = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    held = json.loads(gzip.decompress((HERE / "held-books.json.gz").read_bytes()))
    assert (
        list(doors) == json.loads((HERE / "remote-forecast.json").read_text())["cover"]
    )
    if patterns:
        previous = json.loads(
            gzip.decompress((HERE / "fresh-remote-books.json.gz").read_bytes())
        )
        previous_ordinary = json.loads(
            gzip.decompress((HERE / "remote-books.json.gz").read_bytes())
        )
    seeds = (
        (1500, 1504)
        if patterns
        else ((1504, 1505) if fresh else (1499, 1500, 1501, 1502, 1503))
    )
    for seed in seeds:
        cold = radial["Settlement"](
            radial["prepare"](202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        if fresh:
            sites = {
                h: dict(
                    near=cold.near[h].tolist(),
                    priority=cold.priority[h].tolist(),
                    hand=int(cold.hand[h]),
                    credit=int(cold.credit[h]),
                    debit=int(cold.debit[h]),
                    sent=cold.sent[h].tolist(),
                )
                for h in range(cold.a.sink)
                if cold.a.active[h]
            }
            source = dict(
                sites={str(h): v for h, v in sites.items()},
                modes={"location": {"runs": {}}},
            )
            fresh_sources[str(seed)] = source
        else:
            source = (
                previous["sources"][str(seed)]
                if patterns and seed == 1504
                else get_source(seed)
            )
            sites = {int(h): s for h, s in source["sites"].items()}
        cuts = list(radial["rims"](sites, cold.a.sink))[:9]
        region = cuts[8][0]
        halo = sorted(region - cuts[7][0])[:4]
        pairs = radial["switches"](cold)
        for m in range(16):
            base = radial["settle"](
                cold, [p[(m >> i) & 1] for i, p in enumerate(pairs)]
            )
            if fresh:
                source["modes"]["location"]["runs"][str(m)] = dict(
                    words=native["since"](base, native["checkpoint"](cold))
                )
            assert (
                native["since"](base, native["checkpoint"](cold))
                == source["modes"]["location"]["runs"][str(m)]["words"]
            )
            bits = [int(base.debit[h] - base.credit[h]) - 3 for h in native["DONORS"]]
            choices = (
                [(str(k), k) for k in range(16)]
                if patterns
                else [("balanced", 0), ("opposed", 15)]
            )
            for mode, policy in choices:
                early = [h for h, b in zip(native["DONORS"], bits) if b]
                late = [h for h, b in zip(native["DONORS"], bits) if not b]
                for i, (h, b) in enumerate(zip(halo, bits, strict=True)):
                    n = 2 * (1 - b) if policy >> i & 1 else 1
                    early.extend([h] * n)
                    late.extend([h] * (2 - n))
                bank = radial["reserve"](base, Counter([*early, *late, *doors]))
                start = native["checkpoint"](bank)
                earned = cohort(bank, region, early)
                archive = train if seed in (1501, 1502) else held
                if fresh or patterns:
                    fresh_early[f"{seed}/{m}/{mode}/during"] = dict(
                        tapes={"early": native["since"](bank, start)}
                    )
                else:
                    assert (
                        native["since"](bank, start)
                        == archive[f"{seed}/{m}/{mode}/during"]["tapes"]["early"]
                    )
                start = native["checkpoint"](bank)
                # All callers get their own ordinary unit before their one issue.
                native["advance"](bank, doors, limit=0)
                paid = []
                for home in doors:
                    assert int(bank.debit[home] + bank.credit[home]) == int(start[home])
                    assert bank.funding_log[home, int(start[home])][-1] == 1
                    paid.append([home, int(start[home])])
                    native["pay"](bank, array("i", [home]))
                pulses = native["since"](bank, start)
                start = native["checkpoint"](bank)
                earned.update(cohort(bank, region, late))
                late_book = native["since"](bank, start)
                assert not bank.remaining and earned.total() == 12
                start = native["checkpoint"](bank)
                for h, n in sorted(earned.items()):
                    native["pay"](bank, array("i", [h]) * n)
                out[f"{seed}/{m}/{mode}"] = dict(
                    probes=pulses,
                    openingMarks=paid,
                    late=late_book,
                    tasks=native["since"](bank, start),
                )
                if patterns and policy in (0, 15):
                    old_mode = "balanced" if policy == 0 else "opposed"
                    old = previous["books"] if seed == 1504 else previous_ordinary
                    assert out[f"{seed}/{m}/{mode}"] == old[f"{seed}/{m}/{old_mode}"]
    if patterns:
        return dict(books=out, early=fresh_early)
    return dict(books=out, sources=fresh_sources, early=fresh_early) if fresh else out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--fresh", action="store_true")
    parser.add_argument("--patterns", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(
        run(args.fresh, args.patterns), sort_keys=True, separators=(",", ":")
    ).encode()
    dst = HERE / (
        "fresh-remote-books.json.gz" if args.fresh else "remote-books.json.gz"
    )
    if args.patterns:
        dst = HERE / "pattern-books.json.gz"
    if args.record:
        dst.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == raw
    print("Four remote callers paid on the same bank as the measured source.")
