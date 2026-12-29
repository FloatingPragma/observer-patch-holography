"""Price the six-station return during the original unrestricted one-grant release."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE / "catch_release.py"))
READ = run_path(str(HERE / "catch_release_read.py"))
OPEN, LAB, EXP, X, L, N = (OLD[k] for k in ("OPEN", "LAB", "EXP", "X", "L", "N"))
R = OPEN["R"]
ARCHIVE = LAB["load"](HERE / "catch_release.json.gz")["rows"]
PATHS = {key: READ["walk"](row["suffix"]) for key, row in ARCHIVE.items()}
RING = (X, L, 32670739, 32670748, 32670725, R)
SITES = sorted({N}.union(*PATHS.values()))
assert all(tuple(path[:7]) == (*RING, X) for path in PATHS.values() if path)


def trial(width, sense, case, target):
    key = f"{sense}/{case}/{target}"
    parked, ids = OPEN["flight"](width, sense, case, target, assay=False)
    assert parked.settled and not parked.mask.any()
    bank = LAB["reserve"](parked, [ids[X]])

    def books():
        return {u: bank.words(ids[u]).tobytes().hex() for u in SITES}

    def panel():
        return {
            "prices": {u: EXP["assay"](bank, ids, u) for u in SITES},
            "clocks": {
                u: [int(bank.credit[ids[u]]), int(bank.debit[ids[u]])] for u in SITES
            },
        }

    past = books()
    opening = panel()
    # Every destructive price question goes onto an independent copy.
    LAB["admit"](bank, [ids[X]], limit=0)
    admitted = panel()
    assert books() == past and admitted["clocks"] == opening["clocks"]
    steps = []
    previous = admitted
    for u, v in zip(PATHS[key], PATHS[key][1:]):
        # Advance ordinary unmounted service until v's own next incoming
        # receipt. No station or door is commanded to make this payment.
        credit = previous["clocks"][v][0]
        ns, nr = int(bank.debit.sum()), int(bank.credit.sum())
        while not bank.settled and bank.credit[ids[v]] == credit:
            bank.advance(limit=1)
        assert bank.credit[ids[v]] == credit + 1
        assert (int(bank.debit.sum()), int(bank.credit.sum())) == (ns + 1, nr + 1)
        assert int(bank.debit[ids[u]]) == previous["clocks"][u][1] + 1
        ticket = [u, v, int(bank.words(ids[u])[-1]), int(bank.words(ids[v])[-1])]
        assert nn(u)[ticket[2]] == v and ticket[3] == 3 + OPEN["DRIVE"]["READ"][
            "inbound"
        ](v).index(u)
        current = panel()
        steps.append(dict(ticket=ticket, after=current))
        previous = current
    before_clear = LAB["book"](bank)
    bank.advance()
    assert bank.settled and LAB["book"](bank) == before_clear
    post = books()
    suffix = {str(u): w[len(past[u]) :] for u, w in post.items() if w != past[u]}
    assert all(post[u].startswith(past[u]) for u in SITES)
    assert suffix == ARCHIVE[key]["suffix"]
    clear = panel()
    assert clear == previous
    return dict(past=past, opening=opening, admitted=admitted, steps=steps, clear=clear)


nn = LAB["peers"]


def take(width):
    return dict(
        sites=SITES,
        ring=RING,
        rows={
            f"{sense}/{case}/{target}": trial(width, sense, case, target)
            for sense in (-1, 1)
            for case in ("flight", "last", "blank")
            for target in (X, N)
        },
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "moving_charge.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Verified every first return, payer, receiver clock and price panel on the same free paths at both collars."
    )
