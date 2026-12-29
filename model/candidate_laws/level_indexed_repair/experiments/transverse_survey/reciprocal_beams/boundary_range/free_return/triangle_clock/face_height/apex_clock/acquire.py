"""Call the opposite apex after 64 original unsteered grants on the same bank."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCKS = HERE.parents[1]
FREE = CLOCKS.parent
lab = run_path(str(CLOCKS / "ranging/calls.py"))
reader = run_path(str(FREE / "source_records.py"))
REF = {9: 18, 11: 22}
END = 16
DOSE = 9


def call(parent, caller, target, request, reply, template, reverse=False):
    fuel = {home: 3 * (END + 1) for home in REF.values()}
    bank = lab["reserve"](parent, fuel | {caller: DOSE, target: DOSE})
    begin = lab["checkpoint"](bank)
    lab["advance_reserved"](bank, fuel, limit=0)
    cuts = {}
    first = None
    while True:
        lab["advance_reserved"](bank, limit=1, reverse=reverse)
        ca = lab["intervals"](bank, caller, REF[caller], begin[caller])
        ta = lab["intervals"](bank, target, REF[target], begin[target])
        if request and ca and str(caller) not in cuts:
            cuts[str(caller)] = int(bank.credit[caller] + bank.debit[caller])
            lab["advance_reserved"](bank, {caller: DOSE}, limit=0)
        if (
            template is not None
            and ta
            and first is None
            and ta[-1] != template[len(ta) - 1]
        ):
            first = len(ta)
        if (
            reply is not None
            and first is not None
            and len(ta) == first + reply
            and str(target) not in cuts
        ):
            cuts[str(target)] = int(bank.credit[target] + bank.debit[target])
            lab["advance_reserved"](bank, {target: DOSE}, limit=0)
        if len(ca) == END:
            assert len(ta) == END
            break
        assert not bank.settled
    raw = lab["since"](bank, begin)
    bank.advance(reverse=reverse)
    assert bank.settled
    return dict(words=raw, grantsAtVersion=cuts), ta


def run(seed):
    raw = reader["load"](
        FREE / ("held-books.json.gz" if seed == 1503 else "books.json.gz")
    )
    hist = lab["source_archive"](seed)["modes"]["location"]["runs"]
    cold = lab["Settlement"](
        lab["prepare"](202, seed=seed, stock=4, reverse_priority=True)
    ).advance()
    out = {}
    for m in range(16):
        bank = lab["settle"](cold, lab["grants"](m, lab["PAIRS"], "location"))
        assert lab["since"](bank, lab["checkpoint"](cold)) == hist[str(m)]["words"]
        bank = lab["reserve"](bank, {47: 64})
        for flight in raw[f"{seed}/{m}"]["flights"]:
            old = lab["checkpoint"](bank)
            lab["advance_reserved"](bank, [47])
            assert lab["since"](bank, old) == flight
        assert bank.settled and not bank.remaining
        for caller, target in ((9, 11), (11, 9)):
            assert set(map(int, bank.near[caller])) & set(
                map(int, bank.near[target])
            ) == {2}
            assert REF[caller] in bank.near[caller] and REF[target] in bank.near[target]
            quiet, template = call(bank, caller, target, False, None, None)
            no_request, _ = call(bank, caller, target, False, 0, template)
            assert no_request == quiet
            row = {"quiet": quiet}
            for label, lag in (("pass", None), ("immediate", 0), ("wait", 2)):
                row[label], _ = call(bank, caller, target, True, lag, template)
            if m == 0:
                reverse, _ = call(bank, caller, target, True, 0, template, True)
                assert reverse == row["immediate"]
            out[f"{m}/{caller}"] = row
    return out


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--held", action="store_true")
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Assertions required")
    seed = 1503 if args.held else 1502
    data = json.dumps(run(seed), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / f"books-{seed}.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(path.read_bytes())
    print(
        f"Both clocked apex directions, all sixteen post-flight preparations and controls verified on {seed}."
    )
