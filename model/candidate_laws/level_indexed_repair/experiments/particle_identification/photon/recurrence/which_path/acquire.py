"""Independent local interrogation following an unmarked four-return flight."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
service = runpy.run_path(str(HERE.parent / "acquire.py"))["SERVICE"]
mounted, Settlement, words, reserve, advance = (
    service[k]
    for k in ("mounted", "Settlement", "words", "reserve", "advance_reserved")
)
SOURCE, CLOCK, GATE, START = 1357, 1712, 1765, 1788
GUIDES = {
    1716: (GATE, START, 1791, 1784, 1763, 1716),
    1725: (GATE, START, 1791, 1784, 1773, 1706, 1723, 1726, 1725),
}
HOSTS = {1716: 1719, 1725: 1714}


def shot(radius, side, relay, mode, clocked):
    reader, author = (GATE, CLOCK) if clocked else (1, 0)
    mesh, loc, near = mounted(radius, "primary", 42, reader, author)
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    stock[loc[GATE]] = int(mode == "live")
    stock[loc[1674]] = 0
    for u, offset in ((1714, 2), (1719, 1)):
        hand[loc[u]] = (hand[loc[u]] + offset) % 3
    hand[loc[SOURCE]] = side
    guide = GUIDES[relay]
    for u, v in zip(guide, guide[1:]):
        hand[loc[u]] = near[u].index(v)
    host = HOSTS[relay]
    host_side = near[host].index(relay)
    trap = near[host][(host_side + 1) % 3]
    if mode in ("local", "local-dark"):
        hand[loc[host]] = host_side
        stock[loc[trap]] = 0
    other = next(v for v in near[relay] if v not in (host, guide[-2]))
    if mode in ("offring", "offring-dark"):
        hand[loc[other]] = near[other].index(relay)
        stock[loc[host]] = 0

    grants = {
        "live": [SOURCE],
        "replacement": [SOURCE, START],
        "blank": [START],
        "local": [host, START],
        "local-dark": [START],
        "offring": [other, START],
        "offring-dark": [START],
    }[mode]
    bank = reserve(
        Settlement(replace(mesh, stock=stock, hand=hand)), [loc[u] for u in grants]
    )

    def admit(u):
        advance(bank, [loc[u]], limit=0)

    def next_issue(u):
        i = loc[u]
        debit = int(bank.debit[i])
        for _ in range(2):
            advance(bank, limit=1)
            if bank.debit[i] > debit:
                break
        assert bank.debit[i] == debit + 1
        k = int(bank.words(i)[-1])
        assert 0 <= k < 3
        v = near[u][k]
        j = loc[v]
        receipt = int(bank.words(j)[-1])
        assert 3 <= receipt < 6 and mesh.priority[j, receipt - 3] == i
        return v

    if mode in ("live", "replacement"):
        admit(SOURCE)
        u = SOURCE
        for _ in range(70):
            u = next_issue(u)
            if u == GATE:
                break
        assert u == GATE and bank.credit[loc[CLOCK]] == 4
    elif mode == "local":
        admit(host)
        assert next_issue(host) == relay
        assert next_issue(relay) == host
        assert next_issue(host) == trap
    elif mode == "offring":
        admit(other)
        assert next_issue(other) == relay
        assert next_issue(relay) == host

    if mode == "live":
        assert next_issue(GATE) == START
    else:
        advance(bank)
        assert bank.settled and bank.stock[loc[GATE]] == int(mode == "replacement")
        admit(START)
    for u, v in zip(guide[1:], guide[2:]):
        assert next_issue(u) == v
    next_issue(relay)
    if mode == "replacement":
        assert bank.stock[loc[GATE]] == 1 and bank.debit[loc[GATE]] == 0
    assert not bank.remaining and not bank.page.any() and not bank.mask.any()
    assert clocked or not bank.known.any()
    books = words(bank, loc, near)
    physical = {i: u for u, i in loc.items()}
    ports = {
        ident: [
            list(near[int(ident)]),
            [physical.get(int(k), -1) for k in mesh.priority[loc[int(ident)]]],
        ]
        for ident in books
    }
    reports = bank.front[1, : bank.credit[mesh.bea]].tolist()
    return dict(books=books, reports=reports), ports


def acquire(offring):
    data, ports = {}, {}
    for side in (0, 1):
        for relay in GUIDES:
            menu = (
                ("offring", "offring-dark")
                if offring
                else ("live", "replacement", "blank", "local", "local-dark")
            )
            for mode in menu:
                for clocked in (
                    (False, True) if mode in ("live", "replacement") else (False,)
                ):
                    args = side, relay, mode, clocked
                    row, local_ports = shot(12, *args)
                    assert (row, local_ports) == shot(13, *args)
                    for u, value in local_ports.items():
                        assert ports.setdefault(u, value) == value
                    data[f"{side}/{relay}/{mode}/{int(clocked)}"] = row
    return dict(shots=data, ports=ports)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument(
        "--off-ring", action="store_true", help="run the held off-circuit primer"
    )
    args = parser.parse_args()
    result = acquire(args.off_ring)
    payload = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("offring.json.gz" if args.off_ring else "books.json.gz")
    if args.record:
        with path.open("xb") as stream:
            stream.write(gzip.compress(payload, mtime=0))
    assert gzip.decompress(path.read_bytes()) == payload
    print(f"{len(result['shots'])} preparations matched on physical collars 12 and 13.")
