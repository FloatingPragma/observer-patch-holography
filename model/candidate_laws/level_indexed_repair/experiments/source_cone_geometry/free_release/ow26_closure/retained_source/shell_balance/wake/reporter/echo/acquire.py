"""A caller's source-report echo and independent entrance-grant controls."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FC = run_path(str(HERE / "forecast.py"))
REPORTER = run_path(str(HERE.parent / "acquire.py"))
WAKE = REPORTER["WAKE"]


def acquire(width, batch=False, mark=False):
    rig = WAKE["LAB"]["RIG"]["prepare"](width)
    from engine import Settlement

    a, b, c = rig["homes"]
    loc = rig["loc"]
    base, _ = rig["source_bank"]([a])
    hands = base.hand.copy()
    for site in (b, c):
        hands[loc(site)] = (int(hands[loc(site)]) + 1) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hands, mask=base.mask.copy())
    ).advance()
    reference = json.loads(
        gzip.decompress((HERE.parent / "books.json.gz").read_bytes())
    )
    fork = {b: 30, c: next(h for h in rig["groups"][2] if str(h).endswith("788038"))}
    (score, calls, w, _), eligible = FC["forecast"]()
    assert (score, calls, w, eligible) == (-8, 6, 16, 53)
    roster, collectors = {}, set()
    shot = WAKE["LAB"]["instrument"](rig, roster, collectors)
    result = {}
    for key, trials in reference["rows"].items():
        donor = int(key)
        formed, first = shot(base, donor, 1, {})
        assert first == trials["turned"]["formation"]
        path = FC["WAKE"]["FLIGHT"](donor, first, roster, collectors)
        source = path[-1][1]
        other = c if source == b else b
        result[key] = {}
        for arm, emitter in (
            ("report", source),
            ("matched", fork[source]),
            ("crossed", fork[other]),
            ("off", None),
        ):
            bank = formed
            exposure = None
            if emitter is not None:
                bank, exposure = shot(formed, emitter, 1, {})
            if arm == "report":
                assert exposure == trials["turned"]["reply"]
            runs = []
            start_clock = int(bank.credit[loc(w)])
            if batch:
                bank, fresh = shot(bank, w, 6, {w: 16} if mark else {})
                runs.append(fresh)
            else:
                for j in range(1, 7):
                    bank, fresh = shot(bank, w, 1, {w: 16} if j == 6 else {})
                    runs.append(fresh)
            result[key][arm] = dict(
                source=source,
                exposure=exposure,
                runs=runs,
                clock=[start_clock, int(bank.credit[loc(w)])],
                prices=WAKE["prices"](rig, roster, bank, (b, c)),
            )
    return dict(
        w=w, fork=fork, rows=result, roster=roster, collectors=sorted(collectors)
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--batch", action="store_true")
    parser.add_argument(
        "--mark", action="store_true", help="Mark one prepaid exposure at the caller"
    )
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__ or (args.mark and not args.batch):
        raise SystemExit("Enable assertions and use --mark on a batch.")
    batch = args.batch
    result = acquire(14, batch, args.mark)
    assert result == acquire(18, batch, args.mark)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / (
        "marked.json.gz" if args.mark else "batch.json.gz" if batch else "books.json.gz"
    )
    if args.record:
        with dest.open("xb") as handle:
            handle.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Eight paid donors and four exposures on both collars. Six grants at 16 were",
        "prepaid." if batch else "admitted separately.",
    )
