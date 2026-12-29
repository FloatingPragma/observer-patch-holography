"""Stop both enrolled routes on their first arrival at 24 and price retained work."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SILENT = {4, 43}
REPORTERS = (4, 24, 43)
CASES = {
    "blank": ({}, None),
    "from4": ({4: 1}, 4),
    "from43": ({43: 1}, 43),
    "alsoStored43": ({4: 1, 43: 1}, 4),
}


def visible(books):
    return {k: w for k, w in books.items() if int(k) not in SILENT}


def spending(sample, h, rig, reserve):
    # No fresh grants and no other issuers. At silent h, its three neighbours
    # can count every payout even though its own book is unavailable.
    bank = reserve(sample, {})
    start = rig["point"](bank)
    while True:
        try:
            rig["pay"](bank, array("i", [h]))
        except RuntimeError as e:
            assert str(e) == "native payment failed (8)"
            break
    return dict(status=8, words=visible(rig["since"](bank, start)))


def acquire(phase):
    survey = run_path(str(phase.parents[3] / "acquire.py"))
    rig = survey["rig"]
    reserve = survey["radial"]["reserve"]
    region = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/10/annulus")
    with gzip.open(phase / "books.json.gz", "rt") as f:
        reference = json.load(f)
    data = {}
    for arm, m, bank, *_ in survey["prefix"]["prepared_frames"]():
        if arm != "annulus" or m not in (10, 11):
            continue
        base_prices = {h: spending(bank, h, rig, reserve) for h in REPORTERS}
        data[m] = dict(
            before=base_prices,
            cases={},
            credit24=int(bank.credit[24]),
            page24=int(bank.credit[24] + bank.debit[24]),
        )
        for key, (grants, source) in CASES.items():
            sample = reserve(bank, grants)
            start = rig["point"](sample)
            rig["take"](sample, grants, limit=0)
            if source:
                survey["move"](sample, {source: 1}, stop=24, ring=region)
            for h, n in grants.items():
                assert sample.funding_log[h, int(start[h])][-1] == n
            words = visible(rig["since"](sample, start))
            if source:
                ref = reference[f"{m}/" + ("first" if source == 4 else "second")][
                    "words"
                ]
                assert all(ref[h].startswith(tape) for h, tape in words.items())
            data[m]["cases"][key] = dict(
                challenge=grants,
                words=words,
                after={h: spending(sample, h, rig, reserve) for h in REPORTERS},
            )
            print(m, key, flush=True)
        if m == 11:
            break
    assert set(data) == {10, 11}
    return data


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--phase", type=Path)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Run with assertions.")
    phase = args.phase or next(p for p in HERE.parents if p.name == "phase")
    raw = json.dumps(
        acquire(phase.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Verified eight nonterminal cuts and twenty-four independent post-cut spending forks."
    )
