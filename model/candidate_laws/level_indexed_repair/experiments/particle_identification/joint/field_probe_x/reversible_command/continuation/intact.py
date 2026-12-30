"""Clear the original four captures with their unmodified local doors and balances."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE / "acquire.py"))
RIG = TEST["RIG"]
CREW = TEST["CREW"]
OUT = TEST["OUT"]
WATCH = TEST["WATCH"]
SITE = TEST["SITE"]


def clear(original, at, withdrawn):
    lab = RIG["copy"](original)
    bank = lab.b
    assert not bank.mask.any()
    before = RIG["snapshot"](lab)
    assert all(before[str(u)][0] == 1 + int(u == at) for u in CREW)
    count = {u: int(bank.credit[lab.ids[u]] + bank.debit[lab.ids[u]]) for u in WATCH}
    escrow = int(bank.stock[bank.a.sink])
    tickets = []
    if withdrawn:
        lab.park(at)
    for _ in range(150):
        ready = [u for u in CREW if bank.stock[lab.ids[u]] > 1]
        if not ready:
            break
        (payer,) = ready
        lab.command([lab.ids[payer]])
        ticket = lab.ticket(payer)
        assert ticket[:1] == [payer] and ticket[1] in WATCH
        assert 0 <= ticket[2] < 3 <= ticket[3] < 6
        tickets.append(ticket)
    else:
        raise AssertionError("Original surplus failed to reach any passive buyer")
    after = RIG["snapshot"](lab)
    words = {str(u): bank.words(lab.ids[u])[count[u] :].tobytes().hex() for u in WATCH}
    assert sum(len(word) // 2 for word in words.values()) == len(tickets) * 2
    assert all(after[str(u)][0] == 1 for u in CREW)
    assert int(bank.stock[bank.a.sink]) == escrow + int(withdrawn)
    if withdrawn:
        assert not tickets
    else:
        assert tickets[0][0] == at and tickets[-1][1] in OUT
        assert all(a[1] == b[0] for a, b in zip(tickets, tickets[1:]))
    for u in OUT:
        deposited = bool(tickets) and u == tickets[-1][1]
        assert after[str(u)][0] == before[str(u)][0] + int(deposited)
    row = dict(
        prelude=dict(before=before, after=after, tickets=tickets, words=words),
        start=after,
    )
    row.update(TEST["continuations"](lab))
    return row


def campaign(width, sense, prior):
    flight, stops = RIG["FORK"]["catch"](
        width, sense, SITE["P"], True, stop_numbers=(6, 7, 8)
    )
    alternate, (to_z,) = RIG["FORK"]["catch"](
        width, sense, SITE["Z"], True, stop_numbers=(8,)
    )
    assert json.loads(json.dumps(flight)) == prior["flight"]
    assert json.loads(json.dumps(alternate)) == prior["alternate"]
    captures = {}
    for label, original in zip(("W", "N", "P", "Z"), (*stops, to_z), strict=True):
        at = SITE[label]
        assert (
            RIG["snapshot"](original)
            == prior["stops"][label]["preparation"]["stock_before"]
        )
        captures[label] = {
            arm: clear(original, at, withdrawn)
            for arm, withdrawn in (("intact", False), ("withdrawn", True))
        }
    return dict(flight=flight, alternate=alternate, captures=captures)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a missing archive.")
    prior = json.loads(gzip.decompress((HERE.parent / "current.json.gz").read_bytes()))
    result = {}
    for width, sense in ((5, 1), (6, -1)):
        key = f"{width}/{sense}"
        result[key] = campaign(width, sense, prior[key])
        print(
            f"Verified both physical arms on four original flight cuts at {key}",
            flush=True,
        )
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "intact.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw


if __name__ == "__main__":
    main()
