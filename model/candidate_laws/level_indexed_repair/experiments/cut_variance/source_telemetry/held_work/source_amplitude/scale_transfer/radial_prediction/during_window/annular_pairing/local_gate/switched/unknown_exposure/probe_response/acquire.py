"""Run a full turn of independent funded probes between the two original source windows."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from cases import cases, reader  # noqa: E402

marked = run_path(str(HERE.parent / "mark.py"))
native, radial = marked["native"], marked["radial"]
CALLER = 43
DONORS = (0, 2, 4, 6, 26, 30, 62, 64)


def paid_donors(start, tape):
    flow, _ = reader["payments"](start, reader["book"](tape))
    launches = []
    for h in DONORS:
        n = sum(amount * ((u == h) - (v == h)) for (u, v), amount in flow.items())
        assert n >= 0
        launches.extend([h] * n)
    return launches


def local_book(bank, home, transcripts, phase):
    # Compare the actual serialized entries across the matched preparations.
    # The digest lets the public receipt stay small.
    entries = tuple(
        json.dumps(event, separators=(",", ":"), sort_keys=True).encode() + b"\n"
        for event in bank.journal(home)
    )
    transcripts[phase] = entries
    return [len(entries), sha256(b"".join(entries)).hexdigest()]


def test(
    base, early, late, region, gates, original, reverse=False, transcripts=None, turns=1
):
    funds = (
        Counter(early + late)
        + Counter({h: 5 for h in gates})
        + Counter({CALLER: 3 * turns})
    )
    bank = radial["reserve"](base, funds)
    native["advance"](bank, {h: 2 for h in gates}, limit=0)
    cut = native["checkpoint"](bank)
    native["cohort"](bank, region, early)
    assert native["since"](bank, cut) == original["early"]
    native["advance"](bank, {h: 3 for h in gates}, limit=0)
    record = {}
    if transcripts is not None:
        record["before"] = local_book(bank, CALLER, transcripts, "before")

    def pay(h):
        door = int(bank.hand[h])
        recipient = int(bank.near[h, door])
        native["pay"](bank, array("i", [h]))
        return recipient

    def finish(h):
        while h != CALLER and h in region:
            h = pay(h)

    probe_start = native["checkpoint"](bank)
    if reverse:
        native["advance"](bank, {CALLER: 3}, limit=0)
        contacts = [pay(CALLER) for _ in range(3)]
        for h in reversed(contacts):
            finish(h)
        record["all"] = native["since"](bank, probe_start)
    else:
        record["flights"] = []
        record["marks"] = []
        for _ in range(3 * turns):
            cut = native["checkpoint"](bank)
            native["advance"](bank, [CALLER], limit=0)
            assert bank.funding_log[CALLER, int(cut[CALLER])][-1] == 1
            record["marks"].append(int(cut[CALLER]))
            finish(pay(CALLER))
            record["flights"].append(native["since"](bank, cut))
    if transcripts is not None:
        record["after"] = local_book(bank, CALLER, transcripts, "after")
    cut = native["checkpoint"](bank)
    native["cohort"](bank, region, late)
    record["late"] = native["since"](bank, cut)
    assert not bank.remaining
    return record


def series():
    by_case = {}
    transcripts = {}
    cold_doors = {}
    last_seed, last_mask = None, None
    calibrate = run_path(str(HERE.parents[4] / "forecast.py"))["calibrate"]
    for key, sites, cuts, gates, prior, start, raw in cases():
        seed, mask, arm = key.split("/")
        if seed != last_seed:
            cold = radial["Settlement"](
                radial["prepare"](202, seed=int(seed), stock=4, reverse_priority=True)
            ).advance()
            # Reconcile every issued payload at each of the three doors with
            # the receiver's original words using the installed contact names.
            region = cuts[8][0]
            cold_words = {h: bytes(cold.words(h)) for h in region | set(gates)}
            next_doors = calibrate(sites, cold_words, region)
            cold_doors[seed] = {h: (p - 1) % 3 for h, p in next_doors.items()}
            last_seed, last_mask = seed, None
        if mask != last_mask:
            base = radial["settle"](
                cold,
                [
                    p[(int(mask) >> i) & 1]
                    for i, p in enumerate(radial["switches"](cold))
                ],
            )
            assert native["since"](base, native["checkpoint"](cold)) == prior
            last_mask = mask
        middle = reader["after_source"](start, reader["book"](raw["early"]))
        past = reader["after_source"](middle, reader["book"](raw["probes"]))
        early, late = paid_donors(start, raw["early"]), paid_donors(past, raw["late"])
        assert len(early) + len(late) == 12
        witness = (seed, mask, arm) in {
            ("1505", "9", "balanced"),
            ("1505", "9", "opposed"),
            ("1504", "0", "core"),
            ("1504", "0", "coreReversed"),
        }
        if witness:
            transcripts[key] = {}
        by_case[key] = {
            name: test(
                base,
                early,
                late,
                cuts[8][0],
                gates,
                raw,
                reverse,
                transcripts[key] if witness and not reverse else None,
            )
            for name, reverse in (("serial", False), ("reversed", True))
        }
        if (seed, mask) == ("1505", "9"):
            by_case[key]["long"] = test(
                base, early, late, cuts[8][0], gates, raw, turns=64
            )
    a, b = (transcripts["1505/9/" + arm] for arm in ("balanced", "opposed"))
    assert a["before"] == b["before"] and a["after"] != b["after"]
    a, b = (transcripts["1504/0/" + arm] for arm in ("core", "coreReversed"))
    assert a == b
    return dict(cases=by_case, coldLastIssues=cold_doors)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    raw = json.dumps(series(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("224 full turns and 224 opposite service controls reproduced.")
