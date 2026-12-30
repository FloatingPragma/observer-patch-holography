"""On a fresh terminal bank, test a second autonomous payment from C."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
SUITE = {
    "first": {},
    "second": {"second": True},
    "held": dict(
        receiver_suffix=788054,
        emitter_suffixes=(8, 97, 15),
        clock_path=(788148, 788151, 788144, 788049, 788054),
        allow_censored=True,
    ),
}


def test(initial, fire, bank, c, v, reg, loc, words, clock, bids):
    from continuation import reserve, advance_reserved

    def cut(start, active):
        for site in active:
            reg(int(site))
        return {
            station: bytes(start.words(loc(int(station)))).hex() for station in active
        }

    drive = words(initial, fire)
    # Clock products have all been collected and no grant is outstanding in transit.
    assert bank.settled and (bank.stock[: bank.a.sink] <= 1).all()

    def shoot(start, budget):
        before = sum(clock(start, v))
        arm = reserve(start, [loc(c)] * budget)
        advance_reserved(arm, [loc(c)] * budget, limit=0)
        while not arm.settled and sum(clock(arm, v)) == before:
            arm.advance(limit=1)
        seen = sum(clock(arm, v)) != before
        if seen:
            assert sum(clock(arm, v)) == before + 1
            BASE["RET"](arm, loc(v))
            arm.advance()
        assert arm.settled
        fresh = words(start, arm)
        return dict(
            budget=budget,
            prior=cut(start, fresh),
            words=fresh,
            seen=seen,
            v_cut=before,
            after=sum(clock(arm, v)),
        )

    p = 2 - int(bank.stock[loc(c)])
    results = dict(
        withheld=shoot(bank, 0), one=shoot(bank, 1), threshold=shoot(bank, p)
    )
    assert not results["withheld"]["words"]
    # Independently recover the ready C-to-first-relay direction of the original drive.
    (target,) = [h for h in reg(c)["doors"] if h % 10**6 == 788060]
    staged = bank
    jobs = []
    for _ in range(3):
        active = [loc(c)] * p
        nxt = reserve(staged, active)
        advance_reserved(nxt, active, limit=0)
        offer = BASE["PAY"](nxt, loc(c))
        assert offer
        q = reg(c)["doors"][offer[2] % 8]
        if q == target:
            break
        BASE["RET"](nxt, loc(q))
        if p == 2:
            BASE["RET"](nxt, loc(c))
        nxt.advance()
        assert nxt.settled and nxt.stock[loc(c)] == bank.stock[loc(c)]
        work = words(staged, nxt)
        jobs.append(dict(prior=cut(staged, work), words=work, caught=q))
        staged = nxt
    assert q == target
    results["old_door"] = shoot(staged, p)
    return dict(
        drive_prior=cut(initial, drive),
        drive=drive,
        c=c,
        v=v,
        threshold=p,
        terminal_v=bytes(bank.words(loc(v))).hex(),
        jobs=jobs,
        tests=results,
    )


def capture(experiment=test, suite=SUITE):
    out = {}
    for name, options in suite.items():
        old = BASE["BASE"]["load"](
            HERE.parent
            / {
                "first": "books.json.gz",
                "second": "second.json.gz",
                "held": "held_receiver/books.json.gz",
            }[name]
        )
        for w in (14, 18):
            box = BASE["capture"](w, after_shot=experiment, **options)
            series = {}
            for arm, t in box["trials"]["ring"]["trials"].items():
                for key, r in t["books"].items():
                    series[f"{arm}/{key}"] = r.pop("after_shot")
            assert json.loads(json.dumps(box["trials"])) == old[str(w)]["trials"]
            out[f"{name}/{w}"] = dict(roster=box["roster"], series=series)
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "references.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Three terminal reference experiments reproduce on both collars.")
