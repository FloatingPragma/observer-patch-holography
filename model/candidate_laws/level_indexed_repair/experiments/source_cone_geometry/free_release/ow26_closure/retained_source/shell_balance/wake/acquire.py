"""Form a source, let news escape, then release a separate exterior probe."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "marker_flights/acquire.py"))


def prices(rig, roster, bank, homes):
    from continuation import advance_reserved, reserve

    mesh, loc = rig["mesh"], rig["loc"]
    quotes = {}
    for h in homes:
        ix = loc(h)
        cp = reserve(bank, [ix, ix])
        for cost in (1, 2):
            advance_reserved(cp, [ix], limit=0)
            while not cp.settled and cp.debit[ix] == bank.debit[ix]:
                cp.advance(limit=1)
            if cp.debit[ix] > bank.debit[ix]:
                assert cp.debit[ix] == bank.debit[ix] + 1
                send = int(cp.words(ix)[-1])
                assert send % 8 < 3
                roster[str(h)] = LAB["RIG"]["RIG"]["roster"](mesh, h)
                payee = roster[str(h)]["doors"][send % 8]
                j = loc(payee)
                assert j != mesh.sink and cp.credit[j] == bank.credit[j] + 1
                roster[str(payee)] = LAB["RIG"]["RIG"]["roster"](mesh, payee)
                quotes[h] = [cost, send, int(cp.words(j)[-1])]
                break
        assert h in quotes
    return quotes


def acquire(width):
    rig = LAB["RIG"]["prepare"](width)
    loc = rig["loc"]
    a, b, c = rig["homes"]
    distant = next(h for h in rig["groups"][6] if str(h).endswith("788146"))
    near_c = next(h for h in rig["groups"][2] if str(h).endswith("788060"))
    witness = (124, distant)
    quiet_b = next(h for h in rig["groups"][3] if str(h).endswith("576067"))
    extra = next(h for h in rig["groups"][6] if str(h).endswith("576090"))
    sites = (a, b, c, *witness, extra)
    roster, collectors = {}, set()
    run = LAB["instrument"](rig, roster, collectors)
    clocked = {4, near_c, 12, quiet_b, *sites, 115, 118}

    def stamp(bank):
        return {h: [int(bank.credit[loc(h)]), int(bank.debit[loc(h)])] for h in clocked}

    base, words = rig["source_bank"]([a])
    assert not words
    rows = {}
    for donor, empty in ((4, c), (near_c, b), (12, b), (quiet_b, c)):
        formed, first = run(base, donor, 1, {})
        news, second = run(formed, donor, 1, {})
        _, marked = run(formed, donor, 1, {donor: 16})
        probed, third = run(news, 115, 1, {})
        local, local_news = run(formed, 115, 1, {})
        _, local_probe = run(local, 115, 1, {})
        topped, fill = run(news, empty, 1, {})
        _, full_probe = run(topped, 115, 1, {})
        rows[donor] = dict(
            first=first,
            second=second,
            marked=marked,
            third=third,
            local_news=local_news,
            local_probe=local_probe,
            fill=fill,
            full_probe=full_probe,
            prices={
                name: prices(rig, roster, bank, sites)
                for name, bank in (
                    ("formed", formed),
                    ("news", news),
                    ("probed", probed),
                    ("topped", topped),
                )
            },
            clocks={
                name: stamp(bank)
                for name, bank in (
                    ("base", base),
                    ("formed", formed),
                    ("news", news),
                    ("probed", probed),
                )
            },
        )
    return dict(
        homes=[a, b, c],
        witnesses=[*witness, extra],
        donors=[4, near_c, 12, quiet_b],
        rows=rows,
        roster=roster,
        collectors=sorted(collectors),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    result = acquire(14)
    assert result == acquire(18)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if args.record:
        temp = archive.with_suffix(".tmp")
        temp.write_bytes(gzip.compress(raw, mtime=0))
        temp.replace(archive)
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "Paid source formation, exterior news, free test and controls match on collars 14 and 18."
    )
