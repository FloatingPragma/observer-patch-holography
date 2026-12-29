"""Read the five fixed landing probes and trace the unique uninterrupted surplus."""

from collections import Counter, deque
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
decode_landing = runpy.run_path(str(HERE.parent / "read.py"))["count_readout"]


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def decode(words, roster):
    ledgers = [Counter(), Counter()]
    rows = {}
    for key, raw in words.items():
        site = int(key)
        credit = 0
        row = []
        for byte in bytes.fromhex(raw):
            assert byte < 6
            inc, side = divmod(byte, 3)
            peer = roster[key][inc][side]
            if inc:
                assert peer is not None
                credit += 1
            if peer is not None:
                edge = (peer, site) if inc else (site, peer)
                ledgers[inc][edge] += 1
            row.append((inc, peer, credit))
        rows[site] = row
    assert ledgers[0] == ledgers[1]
    return rows


def trace(rows, start):
    books = {u: deque(values) for u, values in rows.items()}
    route = []
    payer = start
    while books.get(payer):
        inc, peer, credit = books[payer].popleft()
        assert not inc
        receipt = None
        if peer is not None:
            inc, sender, receipt = books[peer].popleft()
            assert inc and sender == payer
        route.append((payer, credit, peer, receipt))
        payer = peer
    assert not any(books.values())
    return route


def read():
    physical = load(HERE.parent / "books-202.json.gz")
    long = load(HERE.parent / "repeats.json.gz")
    for level in (1, 4, 202):
        data = load(HERE / f"level-{level}.json.gz")
        assert data["homes"] == {1: 80, 4: 5120, 202: 3226}[level]
        assert set(map(int, data["rings"])) == ({0} if level == 202 else set(range(12)))
        assert len(data["queries"]) == 20 * len(data["rings"])
        assert len(data["free"]) == 10 * len(data["rings"])
        counts = Counter()
        for key, words in data["queries"].items():
            v, j, turns = key.split("/")
            steps = [1 if k == "+" else -1 for k in turns]
            _, ring = data["rings"][v]
            decode(words, data["roster"])
            landing = decode_landing([words[str(2 * h)] for h in ring])
            ref = physical["cases"][key + "/count"]
            other = physical["stars"][v]
            assert data["rings"][v][0] == other["cycle"]
            assert (
                landing
                == (int(j) + sum(steps)) % 5
                == decode_landing([ref[str(2 * h)] for h in other["ring"]])
            )
        for key, words in data["free"].items():
            v, j, turns = key.split("/")
            sign = 1 if turns == "++" else -1
            _, ring = data["rings"][v]
            expected = [2 * ring[(int(j) + n * sign) % 5] + n % 2 for n in range(13)]
            route = trace(decode(words, data["roster"]), expected[0])
            witness = long["cases"][f"{v}/{j}/{sign}"]["tickets"]
            for n, (payer, credit, peer, receipt) in enumerate(route[:10]):
                assert (payer, peer, receipt) == (expected[n], expected[n + 1], 1)
                assert credit == int(n > 0)
                assert witness[n]["receipt"] == receipt
            assert 11 <= len(route) <= 12
            assert route[10][:2] == (expected[0], 1)
            assert route[10][2] != expected[11]
            assert route[-1][2] != expected[12]
            final = route[-1][2]
            counts[
                "collect" if final is None else "ring" if final // 2 in ring else "away"
            ] += 1
        print(
            f"Level {level}: {len(data['queries'])} shared two-step calls, {len(data['free'])} first-credit circuits; after six pairs {dict(counts)}."
        )


def parked():
    data = load(HERE / "parked.json.gz")
    for level in ("1", "4", "202"):
        panel = data[level]
        sites, roster, cases = panel["sites"], panel["roster"], panel["cases"]
        source, *rest = sites
        relays, catches = rest[:2], rest[2:]
        for i, relay in enumerate(relays):
            catch = catches[i]
            assert catch != source and catch not in roster[str(source)][0]
            assert relay in roster[str(source)][0] and catch in roster[str(relay)][0]
            for name in ("source", "direct+", "direct-", "park"):
                shot = cases[f"{i}/{name}"]
                science = decode(shot["words"], roster)
                if name == "source":
                    assert shot["grant"] == source
                    assert trace(science, source) == [
                        (source, 0, relay, 1),
                        (relay, 1, catch, 1),
                    ]
                else:
                    assert not science
                    assert (
                        shot["grant"]
                        == {
                            "direct+": catches[0],
                            "direct-": catches[1],
                            "park": source ^ 1,
                        }[name]
                    )
                for cut, panel_prices in enumerate(shot["prices"]):
                    holds = {u: int(u in (source, *relays)) for u in sites}
                    if name == "source":
                        holds[(source, relay, catch)[cut]] += 1
                    if name in ("direct+", "direct-"):
                        holds[shot["grant"]] += 1
                    assert set(map(int, panel_prices)) == set(sites)
                    for site in sites:
                        grants, evidence = panel_prices[str(site)]
                        reports = decode(evidence, roster)
                        assert grants == 2 - holds[site]
                        assert len(reports) == 2 and len(reports[site]) == 1
                        inc, to, _ = reports[site][0]
                        assert not inc and reports[to] == [(1, site, 1)]
    print(
        "All 360 independent prices locate the same work advantage at source, relay and catcher; direct deposits stay parked."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read()
    parked()
