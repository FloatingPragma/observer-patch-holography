"""Let two neighbouring probe shops lend a unit to the same released target."""

from copy import deepcopy
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
R = P["RIG"]
PAY = P["BASE"]["PAY"]
WIDE = json.loads(gzip.decompress((HERE.parent / "wider.json.gz").read_bytes()))


def name(b, i):
    return str(2 * b.a.names[int(i) // 2] + int(i) % 2)


def prefix(rev, delay, arm, station, interleave=False):
    b, coord, _ = P["WIDE"](44, rev)
    ids, _, near = R["layout"](202)
    idx = {h: i for i, h in enumerate(b.a.names)}

    def site(p):
        u = ids[p]
        return 2 * idx[u // 2] + u % 2

    loc = R["STATIONS"][station]
    u = site(loc)
    g, buyer, clock = map(site, near(loc))
    source = site(R["CENTRE"])
    motor = site(near(R["CENTRE"])[1])
    early_clock = 3 + list(b.priority[source]).index(motor)
    if delay:
        while early_clock not in b.words(source):
            b.advance(limit=1, reverse=rev)
    early = []
    for p in R["ARMS"][arm]:
        for x, y in zip(R["PATHS"][p], R["PATHS"][p][1:]):
            t = PAY(b, coord[x])
            assert t[:2] == [str(ids[x]), str(ids[y])]
            early.append(t)
    key = f"202/44/{int(rev)}/{int(delay)}"
    ref = WIDE[key][arm]
    assert early == ref["early"]
    tick = 2 + 2 * station + int(delay)
    mark = 3 + list(b.priority[u]).index(clock)
    while sum(int(w) % 8 == mark for w in b.words(u)) < tick:
        b.advance(limit=1, reverse=rev)
    cut = int(b.credit[u] + b.debit[u])
    before = {name(b, i): b.words(i).tobytes().hex() for i in (u, g, buyer, clock)}
    assert all(ref["books"][h].startswith(w) for h, w in before.items())
    intervening = []
    if interleave:
        for i, j in ((u, clock), (u, g), (g, u), (u, buyer)):
            t = PAY(b, i)
            assert t and t[1] == name(b, j)
            intervening.append(t)
    b.advance(limit=1, reverse=rev)
    if not interleave:
        assert len(b.words(u)) > cut and all(int(w) % 8 < 3 for w in b.words(u)[cut:])
    pre = {name(b, i): b.words(i).tobytes().hex() for i in (u, g, buyer, clock)}
    if not interleave:
        assert all(ref["books"][h].startswith(w) for h, w in pre.items())
    return (
        b,
        (u, g, buyer, clock),
        {
            "early": early,
            "tick": tick,
            "beforeIssue": cut,
            "before": before,
            "intervening": intervening,
            "books": pre,
        },
    )


def run(parent, sites, order, operation):
    b = deepcopy(parent)
    u, g, left, right = sites
    pre, commission, probe = {}, [], []

    def action(i, log):
        t = PAY(b, i)
        log.append(
            ["paid", t]
            if t
            else ["refused", name(b, i), int(b.credit[i]), int(b.debit[i])]
        )
        return t

    def buy(i, log):
        t = action(i, log)
        if t is None:
            b.stock[i] += 1
            log.append(["grant", name(b, i)])
            t = action(i, log)
        assert t
        return t

    def state():
        # An ordinary zero bid identifies the next payee or refuses. Starting
        # stocks and prior signed books independently recover the stated holding.
        return [
            [int(b.stock[i]), name(b, int(b.near[i, int(b.hand[i])]))] for i in sites
        ]

    if operation in ("substitute", "broken"):
        t = action(g, commission)
        assert t and t[1] == name(b, u)
        if operation == "substitute":
            t = action(u, commission)
            assert t and t[1] == name(b, left)
    pre["state"] = state()
    pre["signed"] = {name(b, i): b.words(i).tobytes().hex() for i in sites}
    pre["emptyTarget"] = PAY(deepcopy(b), u) is None
    fixed = operation in ("fixed-open", "fixed-shut")
    for i in (right, left) if order else (left, right):
        if fixed:
            for _ in range(1 if i == left else 2):
                b.stock[i] += 1
                commission.append(["grant", name(b, i)])
            ts = [action(i, commission) for _ in range(3)]
            assert all(ts)
        else:
            ts = [buy(i, commission) for _ in range(3)]
        assert ts[-1][1] == name(b, u) and all(t[1] != name(b, u) for t in ts[:-1])
    if not fixed:
        assert b.stock[left] == b.stock[right] == 1
    pre["targetBudget"] = int(b.stock[u]) - 1

    def both(log):
        return [bool(action(i, log)) for i in (left, right)]

    def finish(first, tail=None):
        enrolled = set()
        for kind, *row in commission + probe:
            if kind == "paid":
                enrolled.update(row[0][:2])
            else:
                enrolled.add(row[0])
        home_ix = {h: i for i, h in enumerate(b.a.names)}
        evidence = {}
        for addr in sorted(enrolled):
            raw = int(addr)
            i = home_ix[raw // 2] * 2 + raw % 2
            start = int(parent.credit[i] + parent.debit[i])
            end = b.words(i)[start:].tobytes().hex()
            evidence[addr] = [
                [name(b, j) for j in b.near[i]],
                [name(b, j) for j in b.priority[i]],
                int(parent.stock[i]),
                int(parent.credit[i]),
                int(parent.debit[i]),
                int(parent.hand[i]),
                end,
                int(b.stock[i]),
                int(b.hand[i]),
            ]
        record = {
            "at": pre,
            "commission": commission,
            "actions": probe,
            "first": first,
            "paidBooks": evidence,
        }
        if tail is not None:
            record["tail"] = tail
        return record

    if fixed:
        if operation == "fixed-open":
            assert action(u, probe)
        bill = []
        for i in (left, right):
            start = len(probe)
            for _ in range(3):
                buy(i, probe)
            bill.append(sum(k == "grant" for k, *_ in probe[start:]))
        return finish(bill)
    if operation.startswith("standard"):
        j = {"standard-B": left, "standard-C": right, "standard-dark": None}[operation]
        if j is not None:
            from_outside = next(int(v) for v in b.near[j] if v != u)
            for _ in range(3):
                t = buy(from_outside, probe)
                if t[1] == name(b, j):
                    break
                assert t[1] not in (name(b, left), name(b, right), name(b, u))
            else:
                raise AssertionError("calibration payment missed probe")
        first = both(probe)
        return finish(first)
    if operation == "shutter":
        return finish(both(probe))
    # Close the turn with three actual returns. The first is purchased from the
    # two deposited inputs alone; top up the third only after the early bids.
    t = action(u, probe)
    assert t
    first = both(probe)
    b.stock[u] += 1
    probe.append(["grant", name(b, u)])
    assert action(u, probe) and action(u, probe)
    tail = both(probe)
    return finish(first, tail)


def main():
    archive = {}
    for rev in (False, True):
        for delay in (0, 1):
            for arm in (*R["ARMS"], "early-local"):
                for station in range(3):
                    b, sites, pre = prefix(
                        rev,
                        delay,
                        "blank" if arm == "early-local" else arm,
                        station,
                        arm == "early-local",
                    )
                    modes = ["science", "fixed-open", "fixed-shut"]
                    if arm == "blank":
                        modes += [
                            "substitute",
                            "broken",
                            "standard-B",
                            "standard-C",
                            "standard-dark",
                        ]
                    if arm == "both":
                        modes += ["shutter"]
                    charts = {
                        name(b, i): [
                            [name(b, j) for j in arr[i]] for arr in (b.near, b.priority)
                        ]
                        for i in sites
                    }
                    rec = {
                        f"{op}/{direction}": run(b, sites, direction, op)
                        for op in modes
                        for direction in (
                            (0, 1) if op in ("science", "substitute") else (0,)
                        )
                    }
                    key = f"{int(rev)}/{delay}/{arm}/{station}"
                    archive[key] = {
                        "sites": [name(b, i) for i in sites],
                        "initial": [int(b.a.stock[i]) for i in sites],
                        "charts": charts,
                        "prefix": pre,
                        "runs": rec,
                    }
                print(int(rev), delay, arm, flush=True)
    raw = json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()
    tgt = HERE / "books.json.gz"
    if sys.argv[1:] == ["--record"] and not tgt.exists():
        tgt.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(tgt.read_bytes()) == raw


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
