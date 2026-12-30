"""Reopen a blinded source, release once, then buy work on copies at its landings."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "acquire.py"))
N, R, load = (PREVIOUS[k] for k in ("N", "R", "load"))
SOURCE = HERE.parents[2]


def pages(old, new, homes):
    return {
        str(h): new.words(h)[int(old.credit[h] + old.debit[h]) :].tobytes().hex()
        for h in homes
        if old.credit[h] != new.credit[h] or old.debit[h] != new.debit[h]
    }


def purchase(bank, grants):
    branch = N["reserve"](bank, grants)
    N["advance_reserved"](branch, grants)
    assert branch.settled
    return branch


def survey(bank, sites, watched):
    books = {}
    for dose in (48, 96):
        for h in sites:
            books[f"{h}/{dose}"] = pages(bank, purchase(bank, {h: dose}), watched)
    books["zero"] = pages(bank, purchase(bank, {}), watched)
    return books


def radar(bank, q, d, homes, armed):
    """Use a fresh bit. D can mark only after it actually receives the single flight."""
    trial = N["reserve"](bank, {q: 1})
    trial.mask[:] &= 30
    N["advance_reserved"](trial, {q: 1}, limit=0)
    stamp_at = None
    while not trial.settled:
        old = int(trial.credit[d])
        trial.advance(limit=1)
        if stamp_at is None and trial.credit[d] != old:
            stamp_at = int(trial.credit[d])
            if armed:
                trial.mask[d] |= 1
    return dict(stamp=stamp_at, pages=pages(bank, trial, homes))


def acquire(level, control=False, sixth=False):
    row = load(SOURCE / "late.json.gz")[str(level)]
    old = load(HERE.parent / "books.json.gz")[str(level)]
    amounts = load(HERE.parents[1] / "amounts.json.gz")[str(level)]
    base = N["Settlement"](N["prepare"](level)).advance()
    chart = {int(k): v for k, v in row["chart"].items()}
    d, caller = row["target"], row["source"]
    sink = row["sink"]
    assert all([list(base.near[h]), list(base.priority[h])] == chart[h] for h in chart)
    assert all([base.debit[h], base.credit[h]] == row["opening"][str(h)] for h in chart)
    cases = {}

    def panel(opening, h, n, expected_source, shots, key):
        vacancy = N["reserve"](opening, [caller])
        vacancy.stock[d] -= 1
        vacancy.stock[sink] += 1
        bank = purchase(vacancy, {h: n})
        assert pages(vacancy, bank, chart) == expected_source
        cases[key] = {}
        launchers = (51, 11) if level == 1 else (440, 258, 78)
        for q in launchers:
            prior = shots[str(q)]["words"]
            path, _ = R["flight"](prior, q, chart, sink)
            sites = sorted({d, q, *(v for _, _, v in path[:2] if v != sink)})
            if control:
                sites = sorted(set(sites) | {row["standardSources"][2]})
            if sixth:
                if len(sites) != 5:
                    continue
                sites = sorted(set(sites) | {row["standardSources"][3]})
            watched = set(sites) | {v for u in sites for v in chart[u][0] if v != sink}
            trial = N["reserve"](bank, {q: 1})
            N["advance_reserved"](trial, {q: 1}, limit=0)
            cuts = []
            for idx in range(1 + min(2, len(path))):
                prefix = pages(bank, trial, chart)
                assert R["flight"](prefix, q, chart, sink)[0] == path[:idx]
                if not control or idx == 1:
                    cuts.append(
                        dict(prefix=prefix, books=survey(trial, sites, watched))
                    )
                if idx < min(2, len(path)):
                    payer = path[idx][0]
                    count = int(trial.debit[payer])
                    while trial.debit[payer] == count:
                        assert not trial.settled
                        trial.advance(limit=1)
            trial.advance()
            assert pages(bank, trial, chart) == prior
            data = dict(cuts=cuts, sites=sites)
            if (
                not control
                and level == 2
                and h == caller
                and n in (0, 1, 2, 3)
                and q in (440, 258)
            ):
                data["radar"] = [
                    radar(bank, q, d, chart, armed) for armed in (False, True)
                ]
            cases[key][str(q)] = data

    for arm in amounts["trials"]:
        h, n = arm["caller"], arm["count"]
        if level == 1 and (h != caller or n != 1):
            continue
        if level == 2 and not (h == caller or (h == 26 and n in (1, 2))):
            continue
        key = f"{h}/{n}"
        panel(base, h, n, arm["clearance"], old["records"][key], key)
        print(level, key, flush=True)
    if level == 1:
        alt = load(HERE.parents[1] / "controls.json.gz")["1"]["runs"]["56"]
        primed = purchase(base, {56: 1})
        assert pages(base, primed, chart) == alt["prelude"]
        panel(primed, caller, 1, alt["flight"], old["control"], "primed")
    return cases


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--control", "--sixth"}:
        raise SystemExit("Enable assertions; the recording option is --record.")
    for level in (1, 2):
        sixth = "--sixth" in sys.argv
        control = "--control" in sys.argv or sixth
        raw = json.dumps(
            acquire(level, control, sixth), sort_keys=True, separators=(",", ":")
        ).encode()
        target = (
            HERE
            / f"{'sixth' if sixth else 'control' if control else 'level'}-{level}.json.gz"
        )
        if "--record" in sys.argv:
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
