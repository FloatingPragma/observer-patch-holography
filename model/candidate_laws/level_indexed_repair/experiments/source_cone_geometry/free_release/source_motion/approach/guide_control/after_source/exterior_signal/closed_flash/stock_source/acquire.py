"""Release a fixed probe train before or after a separately bid source loading."""

from collections import Counter
from pathlib import Path
from runpy import run_path
from functools import partial
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
MOUNT = run_path(str(HERE.parent / "acquire.py"))
OPT = MOUNT["OPT"]
CHECK = (0, 1, 4, 16, 48, 96)
PROFILES = {"single": (0,), "triple": (0, 3, 6), "held": (1, 4)}
MIX = (2, 5, 2, 5, 2, 2)


def acquire(
    base,
    active,
    quiet,
    ring,
    drive,
    layers,
    loc,
    reg,
    words,
    clock,
    bids,
    send,
    *,
    shifted=False,
):
    from continuation import reserve, advance_reserved

    homes = sorted(set(ring).union(*layers))
    initial = {str(p): bytes(base.words(loc(p))).hex() for p in homes}
    assert not (base.mask & 16).any()
    shots = {}
    std = {}
    for mode, start in (("drive", active), ("quiet", quiet)):
        for profile, ix in ({"shifted": (3, 6)} if shifted else PROFILES).items():
            sources = [ring[i] for i in ix]
            empty = reserve(start, [])
            for p in sources:
                OPT["RET"](empty, loc(p))
            assert not words(start, empty)

            def price(old, site):
                tries = []
                for n in (0, 1, 2):
                    funds = [loc(site)] * n
                    check = reserve(old, funds)
                    advance_reserved(check, funds, limit=0)
                    paid = OPT["PAY"](check, loc(site))
                    fresh = words(old, check)
                    assert bool(fresh) == bool(paid)
                    tries.append(fresh)
                    if paid:
                        return tries
                raise AssertionError("Neither source bid paid.")

            def prices(bank):
                return {str(p): price(bank, p) for p in sources}

            loaded = reserve(empty, [loc(p) for p in sources])
            advance_reserved(loaded, [loc(p) for p in sources])
            assert not words(empty, loaded)
            blank_bid, full_bid = prices(empty), prices(loaded)
            assert all(len(q) == 3 for q in blank_bid.values())
            assert all(len(q) == 2 for q in full_bid.values())
            std[f"{mode}/{profile}"] = [sources, blank_bid, full_bid]
            for screen, enrolled in zip(("near", "far"), layers):
                stops = set(enrolled)

                def release(run, emitter):
                    before = {p: sum(clock(run, p)) for p in homes}
                    debit = int(run.debit.sum())
                    arrived = None
                    advance_reserved(run, [loc(emitter)], limit=0)
                    while not run.settled:
                        run.advance(limit=1)
                        fresh = [p for p in stops if sum(clock(run, p)) > before[p]]
                        if fresh:
                            (arrived,) = fresh
                            OPT["RET"](run, loc(arrived))
                            run.advance()
                            break
                    assert run.settled
                    suffix = {
                        str(p): bytes(run.words(loc(p))[before[p] :]).hex()
                        for p in homes
                        if sum(clock(run, p)) > before[p]
                    }
                    assert sum(len(s) for s in suffix.values()) == 4 * (
                        int(run.debit.sum()) - debit
                    )
                    return [emitter, arrived, suffix]

                train = [ring[MIX[j % len(MIX)]] for j in range(max(CHECK))]
                for tagged in (0, 1) if profile == "held" else (0,):
                    for arm, seed in (("blank", empty), ("early", loaded)):
                        run = reserve(seed, Counter(loc(p) for p in train))
                        if arm == "early" and tagged:
                            for p in sources:
                                run.mask[loc(p)] |= 16
                        captures = []
                        late = {}
                        at_cut = {}
                        for n in range(len(train) + 1):
                            if n in CHECK:
                                at_cut[n] = prices(run)
                                if arm == "blank":
                                    extra = reserve(run, [loc(p) for p in sources])
                                    aliquots = []
                                    for p in sources:
                                        if tagged:
                                            extra.mask[loc(p)] |= 16
                                        aliquots.append(release(extra, p))
                                    late[n] = aliquots
                            if n < len(train):
                                captures.append(release(run, train[n]))
                        shots[f"{mode}/{profile}/{screen}/{tagged}/{arm}"] = dict(
                            captures=captures, late=late, prices=at_cut
                        )
    return dict(initial=initial, drive=drive, layers=layers, standards=std, shots=shots)


if __name__ == "__main__":
    args = set(sys.argv[1:])
    if not __debug__ or args - {"--record", "--shift"}:
        raise SystemExit("Enable assertions.")
    data = {
        str(w): MOUNT["capture"](w, readout=partial(acquire, shifted="--shift" in args))
        for w in (14, 18)
    }
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / ("shifted.json.gz" if "--shift" in args else "books.json.gz")
    if "--record" in args:
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("All funding schedules, bid challenges and late aliquots reproduced.")
