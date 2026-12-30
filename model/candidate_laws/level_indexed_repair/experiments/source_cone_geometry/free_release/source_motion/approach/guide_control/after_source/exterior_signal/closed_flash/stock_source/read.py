"""Check source prices and replay each transfer, count and absorption from signed words."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))
load, books = LAB["load"], LAB["opt"]["books"]
ordinary = LAB["opt"]["ordinary"]
CUT = (0, 1, 4, 16, 48, 96)
IX = {"single": (0,), "triple": (0, 3, 6), "held": (1, 4), "shifted": (3, 6)}
MIX = (2, 5, 2, 5, 2, 2)


def prices(record, prior, chart, stocks):
    for home, attempts in record.items():
        h = int(home)
        assert len(attempts) == 3 - stocks[h] and attempts[:-1] == [{}] * (
            len(attempts) - 1
        )
        _, tickets, _ = books(prior, attempts[-1], chart)
        ((issue, receipt),) = tickets.items()
        assert issue[0] == h and receipt[0] in chart[home]["doors"]


class Ledger:
    def __init__(self, initial, sources, loaded, screen):
        self.prior = dict(initial)
        self.stocks = {int(h): int(loaded or int(h) not in sources) for h in initial}
        self.screen = set(screen)
        self.hits = Counter()
        self.edges = Counter()
        self.signals = []

    def fork(self):
        other = Ledger(self.prior, [], True, self.screen)
        other.stocks = self.stocks.copy()
        other.hits = self.hits.copy()
        other.edges = self.edges.copy()
        other.signals = list(self.signals)
        return other

    def follow(self, shot, chart):
        payer, detector, words = shot
        event, tickets, _ = books(self.prior, words, chart)
        route = ordinary(payer, tickets, set())
        assert len(route) == len(tickets)
        prev = None
        self.stocks[payer] += 1
        for u, z in route:
            a, b = u[0], z[0]
            if prev is not None:
                assert a == prev[0] and u[1] == prev[1] + 1
            assert a not in self.screen and self.stocks[a] >= 2
            self.stocks[a] -= 1
            self.stocks[b] += 1
            self.edges[a, b] += 1
            prev = z
        if detector is None:
            assert prev is None or prev[0] not in self.screen
            item = None
        else:
            assert route and prev[0] == detector and detector in self.screen
            assert self.stocks[detector] >= 2
            self.stocks[detector] -= 1
            port = event[prev] % 8 - 3
            assert chart[str(detector)]["incoming"][port] == route[-1][0][0]
            self.hits[detector, port] += 1
            item = (detector, port, bool(event[prev] // 8 & 16))
        self.signals.append(item)
        assert all(0 <= stock <= 1 for stock in self.stocks.values())
        for key, suffix in words.items():
            self.prior[key] += suffix


def trace(b, chart, prefix, standard, screen, history, marked):
    sources, empty_bid, full_bid = standard
    full = Ledger(prefix, sources, True, screen)
    blank = Ledger(prefix, sources, False, screen)
    prices(empty_bid, prefix, chart, blank.stocks)
    prices(full_bid, prefix, chart, full.stocks)
    e, b0 = history["early"], history["blank"]
    assert not e["late"] and set(b0["late"]) == set(map(str, CUT))
    assert len(e["captures"]) == len(b0["captures"]) == 96
    mature = None
    vector = None
    train = [b["ring"][i] for i in MIX]
    for n in range(97):
        excess = full.hits.copy()
        excess.subtract(blank.hits)
        assert min(excess.values(), default=0) >= 0 and excess.total() <= len(sources)
        misses_full = n - full.hits.total()
        misses_blank = n - blank.hits.total()
        assert misses_blank - misses_full == excess.total()
        assert (
            sum(abs(value) for value in excess.values())
            + abs(misses_blank - misses_full)
            == 2 * excess.total()
        )
        if str(n) in b0["late"]:
            for book, record in ((full, e), (blank, b0)):
                price = record["prices"][str(n)]
                assert set(price) == set(map(str, sources))
                prices(price, book.prior, chart, book.stocks)
            if mature is None and all(blank.stocks[h] for h in sources):
                mature = n
            late = blank.fork()
            aliquots = b0["late"][str(n)]
            assert [a[0] for a in aliquots] == sources
            for shot in aliquots:
                late.follow(shot, chart)
            assert late.hits == full.hits and late.edges == full.edges
            assert late.stocks == full.stocks
            vector = tuple(
                sorted((p % 10**6, d, m) for (p, d), m in excess.items() if m)
            )
        if n < 96:
            payer = train[n % len(train)]
            assert e["captures"][n][0] == payer == b0["captures"][n][0]
            full.follow(e["captures"][n], chart)
            blank.follow(b0["captures"][n], chart)

    def stop(signal):
        return signal[:2] if signal else None

    changed = sum(
        stop(x) != stop(y) for x, y in zip(full.signals, blank.signals, strict=True)
    )
    tagged = sum(bool(z and z[-1]) for z in full.signals)
    assert all(z is None or not z[-1] for z in blank.signals)
    assert marked or not tagged
    assert mature is not None
    return vector, changed, tagged, mature


def untag(raw):
    if isinstance(raw, dict):
        return {k: untag(v) for k, v in raw.items()}
    if isinstance(raw, list):
        return [untag(v) for v in raw]
    if isinstance(raw, str):
        return bytes(c & 127 for c in bytes.fromhex(raw)).hex()
    return raw


def audit(archive):
    chart, ring = archive["roster"], archive["ring"]
    scores = {}
    for mode, rig in archive["trials"].items():
        baseline = rig["initial"]
        driveprefix = dict(baseline)
        route, _ = LAB["follow"](ring[0], rig["drive"], driveprefix, chart)
        assert route == (ring if mode == "ring" else [ring[0], ring[1], ring[0]])
        screens = dict(zip(("near", "far"), rig["layers"]))
        for ident, standard in rig["standards"].items():
            state, prof = ident.split("/")
            src, _, _ = standard
            assert src == [ring[i] for i in IX[prof]]
            prior = driveprefix if state == "drive" else baseline
            for screen, outer in screens.items():
                for tag in (0, 1) if prof == "held" else (0,):
                    stem = f"{ident}/{screen}/{tag}"
                    both = {
                        arm: rig["shots"][f"{stem}/{arm}"] for arm in ("early", "blank")
                    }
                    result = trace(archive, chart, prior, standard, outer, both, tag)
                    scores[mode, state, prof, screen, tag] = result
                    if tag:
                        for arm in both:
                            assert (
                                untag(both[arm])
                                == rig["shots"][f"{ident}/{screen}/0/{arm}"]
                            )
    return scores


def main():
    results = {}
    for filename in ("books.json.gz", "shifted.json.gz"):
        data = load(HERE / filename)
        assert (
            set(data) == {"14", "18"} and data["14"]["trials"] == data["18"]["trials"]
        )
        one = audit(data["14"])
        assert one == audit(data["18"])
        results.update(one)
    for prof in ("single", "triple", "held", "shifted"):
        for sc in ("near", "far"):
            result = results["ring", "drive", prof, sc, int(prof == "held")]
            print(
                prof,
                sc,
                "distinct excess ports and counts, changed individual outcomes, marked arrivals, first registered all-filled checkpoint:",
                result,
            )
    assert results["ring", "drive", "held", "near", 1] == (
        ((12, 2, 1), (788146, 0, 1)),
        67,
        92,
        4,
    )
    assert results["ring", "drive", "held", "far", 1] == (
        ((25, 0, 1), (788046, 1, 1)),
        72,
        96,
        4,
    )
    for sc in ("near", "far"):
        assert (
            results["ring", "drive", "held", sc, 0][0]
            != results["ring", "drive", "shifted", sc, 0][0]
        )
    print(
        "All local bids, signed paths, per-payer balances, per-port forecasts and tag controls verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
