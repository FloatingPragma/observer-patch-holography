"""Read branch choices from bilateral science and independent closing receipts."""
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
OLD = runpy.run_path(str(HERE.parent / "opaque_arm/read.py"))
load = OLD["load"]
DRIVE = (2004, 2014, 1994)
OUTPUTS = (160, 2009, 1999)
PAYERS = (417, 2014, 1994)
CLOSERS = (1601, 1986, 1992)


def suffix(full, past):
    assert all(full[u].startswith(raw) for u, raw in past.items())
    return {u: raw[len(past.get(u, "")):] for u, raw in full.items()
            if raw != past.get(u, "")}


def ticket(books, roster):
    issued, received = Counter(), Counter()
    for name, raw in books.items():
        u = int(name)
        doors = roster[name]
        for word in bytes.fromhex(raw):
            code, mark = word & 7, word >> 3
            if code < 3:
                issued[u, doors[code], mark] += 1
            else:
                assert code < 6
                received[sorted(doors)[code-3], u, mark] += 1
    assert issued == received
    return issued


def following(books, roster, start, destination, mark):
    """Consume every subsequent word, including returns to an earlier station."""
    queues = {int(u): list(bytes.fromhex(raw)) for u, raw in books.items()}
    u = start
    path = [u]
    while queues.get(u):
        send = queues[u].pop(0)
        assert send >> 3 == mark and send & 7 < 3
        v = roster[str(u)][send & 7]
        assert queues[v].pop(0) == (mark << 3) + 3 + sorted(roster[str(v)]).index(u)
        path.append(v)
        u = v
    assert not any(queues.values()) and u == destination
    return path


def main():
    data = load(HERE / "books.json.gz")
    old = load(HERE.parent / "angular_aperture/books.json.gz")
    rows, roster = data["rows"], data["roster"]
    assert len(rows) == 128
    paths, outcomes = {}, {}
    for sector, sense, k, mode, emit, tag in product(
        (2, 4), (-1, 1), range(4), ("paid", "preset"), (0, 1), (0, 1)
    ):
        key = f"{sector}/{sense}/{k}/{mode}/{emit}/{tag}"
        row = rows[key]
        assert row["admission"] == [162, 1940 if emit else 189]
        before, after, science, closed = (row[t] for t in ("before", "after", "science", "closed"))
        protocol = Counter({(162, 185, 0): 1})
        if emit:
            protocol[1940, 2035, tag] += 1
        assert ticket(before, roster) == protocol
        drive = suffix(after, before)
        paid = k if mode == "paid" else 0
        assert row["drive"] == [2011] * paid + list(DRIVE[paid:])
        assert ticket(drive, roster) == Counter((2011, v, 0) for v in DRIVE[:paid])
        moving = suffix(science, after)
        ticket(moving, roster)
        closing = suffix(closed, science)
        assert ticket(closing, roster) == Counter((u, v, 0) for u,v in zip(CLOSERS, OUTPUTS))
        clicks = []
        for u, payer, closer in zip(OUTPUTS, PAYERS, CLOSERS, strict=True):
            raw = bytes.fromhex(closed[str(u)])
            expect = sorted(roster[str(u)])
            assert raw[-1] == 3 + expect.index(closer)
            assert raw[:-1] in (b"", bytes([(tag << 3) + 3 + expect.index(payer)]))
            clicks.append(int(len(raw) == 2))
        assert sum(clicks) == emit
        if emit:
            port = OUTPUTS[clicks.index(1)]
            path = following(moving, roster, 2035, port, tag)
            assert path.count(2011) == int(sector == 2)
            assert port == (OUTPUTS[k % 3] if sector == 2 else 160)
            paths[sector,sense,k,mode,tag] = path
            outcomes[sector,sense,k,mode,tag] = port
        else:
            assert not moving
        preset = rows[f"{sector}/{sense}/{k}/preset/{emit}/{tag}"]
        assert moving == suffix(preset["science"], preset["after"])
        assert closing == suffix(preset["closed"], preset["science"])
        if emit and tag == 0 and k in (0, 3):
            previous = dict(old["books"][f"{sector}/{sense}/open"])
            assert previous.pop("167") == "02" and previous["160"] == "0403"
            previous["160"] = "04"
            assert previous.pop("1940") == "00" and previous["2035"].startswith("03")
            previous["2035"] = previous["2035"][2:]
            assert moving == previous
    for sector, sense, mode, tag in product((2, 4), (-1,1), ("paid","preset"), (0,1)):
        assert paths[sector,sense,0,mode,tag] == paths[sector,sense,3,mode,tag]
        ports = [outcomes[sector,sense,k,mode,tag] for k in range(3)]
        score = Fraction(len(set(ports)), 3)
        assert score == (1 if sector == 2 else Fraction(1,3))
    print("Occupied arm: 160, 2009, 1999, 160. Bypass: 160 throughout. All 64 source-off controls are dark.")
    print("All 64 matched pairs have word-identical post-actuation science and closing suffixes.")
    print("Three-setting success 1, versus the at-most-2/3 single-use two-arm scalar-phase bound.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
