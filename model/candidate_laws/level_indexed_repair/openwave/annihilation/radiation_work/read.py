"""Cold score of the work witnesses and the two receipt-clock powers."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXCHANGE = HERE.parents[2] / "experiments/particle_identification/photon/exchange"
GATES = (1301, 1311)
MARKERS = {1394: 1399, 1302: 1297, 1308: 1285, 1304: 1283}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def decode(books, doors):
    sent, got = Counter(), Counter()
    for station, text in books.items():
        u = int(station)
        near = doors[u]
        priority = sorted(v for v in near if v // 2 % 257 != 139)
        for w in bytes.fromhex(text):
            assert w < 6, "This experiment uses unmarked native payments"
            if w < 3:
                sent[u, near[w]] += 1
            else:
                got[priority[w - 3], u] += 1
    assert Counter({k: n for k, n in sent.items() if k[1] // 2 != 653}) == got
    return sent, got


def workprice(tests, d, doors):
    witnesses = [v for v in doors[d] if v // 2 != 653]
    answers = []
    assert len(tests) == 7
    for exposure in tests:
        _, received = decode(exposure["task"], doors)
        _, closed = decode(exposure["close"], doors)
        for v in witnesses:
            assert sum(n for (_, w), n in closed.items() if w == v) == 1
            assert closed[MARKERS[v], v] == 1
            assert all(u == d for (u, w) in received if w == v)
        answers.append(all(received[d, v] == 2 for v in witnesses))
    price = answers.index(True)
    assert answers == [k >= price for k in range(7)]
    return price


def output_entries(book, gate, doors):
    ticks = 0
    result = {}
    for entry, w in enumerate(book, 1):
        assert w < 6
        if w >= 3:
            ticks += 1
        elif doors[gate][w] // 2 == 653:
            result[entry] = ticks
    return result


def audit(cuts, science, doors):
    expected = {
        (d, i): t
        for d in GATES
        for i, t in output_entries(
            bytes.fromhex(science.get(str(d), "")), d, doors
        ).items()
    }
    observations = Counter()
    dates = {}
    for cut in cuts:
        d, i = cut["gate"], cut["entry"]
        prefix = bytes.fromhex(cut["prefix"])
        word = cut["sinkWord"]
        original = bytes.fromhex(science[str(d)])
        assert original[:i] == prefix + bytes([word]) and doors[d][word] // 2 == 653
        assert (d, i) not in dates
        dates[d, i] = sum(w >= 3 for w in prefix)
        witnesses = [v for v in doors[d] if v // 2 != 653]
        sham, _ = decode(cut["sham"]["positioning"], doors)
        assert sorted(sham.elements()) == sorted((d, v) for v in doors[d])
        alignment, _ = decode(cut["alignment"], doors)
        assert sorted(alignment.elements()) == sorted((d, v) for v in witnesses)
        prices = tuple(
            workprice(t, d, doors)
            for t in (cut["before"], cut["after"], cut["sham"]["grants"])
        )
        before, after, sham_price = prices
        assert after == before + 1 and sham_price == before
        observations[prices] += 1
    assert dates == expected
    return observations, dates


def check():
    archive = load(HERE / "books.json.gz")
    doors = {int(k): v for k, v in archive["doors"].items()}
    number = load(EXCHANGE / "number/books.json.gz")
    two = load(EXCHANGE / "books.json.gz")
    for d in GATES:
        refs = archive["calibration"][str(d)]
        assert [workprice(r, d, doors) for r in refs] == [6, 5, 4, 3, 2]
    totals = Counter()
    cases = archive["cases"]
    assert {
        k.removeprefix("number/") for k in cases if k.startswith("number/")
    } == number["cases"].keys()
    assert {
        k.removeprefix("exchange/") for k in cases if k.startswith("exchange/")
    } == {
        f"{opening}/{mode}/blank"
        for opening in (42, 2, 15, 0)
        for mode in ("same", "clear")
    }
    for key, cuts in cases.items():
        family, k = key.split("/", 1)
        if family == "number":
            science = number["cases"][k]["science"]
            n = int(k.rsplit("/", 1)[1])
        else:
            science = two["shots"][k]["books"]
            n = 2
        observed, _ = audit(cuts, science, doors)
        assert observed == ({(5, 6, 5): n} if n else {})
        totals[family] += n
    assert totals == {"number": 48, "exchange": 16}
    lab = {}
    equal = {1301: ["primary/42/A/2", "held/42/A/2"], 1311: ["primary/2/B/2"]}
    for gate in GATES:
        both = {}
        for mode in ["each", "batch"]:
            out = archive["controls"][f"{gate}/{mode}"]
            sent, received = decode(out["books"], doors)
            _, close = decode(out["close"], doors)
            assert close[1394 if gate == 1301 else 1308, gate] == 1
            assert {k[0] for k in sent} == {
                gate,
                *(v for v in doors[gate] if v // 2 != 653),
            }
            assert all(1676 not in k and 1679 not in k and 1689 not in k for k in sent)
            assert sent[gate, 1306] == 2
            assert all(received[v, gate] == 2 for v in doors[gate] if v // 2 != 653)
            observed, dates = audit(out["cuts"], out["books"], doors)
            assert len(dates) == 2
            t = sorted(dates.values())
            power = sum((-1) ** tick for tick in t) ** 2
            sequence = bytes.fromhex(out["books"][str(gate)])
            both[mode] = tuple(w for w in sequence if w >= 3)
            if mode == "each":
                assert t == [1, 4] and power == 0 and observed == {(5, 6, 5): 2}
                for k in equal[gate]:
                    original = number["cases"][k]
                    assert out["books"][str(gate)] == original["science"][str(gate)]
                    assert (
                        out["books"][str(gate)] + out["close"][str(gate)]
                        == original["closed"][str(gate)]
                    )
            else:
                assert (
                    t == [4, 4]
                    and power == 4
                    and observed == {(2, 3, 2): 1, (5, 6, 5): 1}
                )
            lab[f"{gate}/{mode}"] = {"credits": t, "modulationPower": power}
        assert both["each"] == both["batch"]
    return {
        "scientificReleases": len(cases),
        "disposals": dict(totals),
        "priceBeforeAfterSham": [5, 6, 5],
        "substitution": lab,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the observer records.")
    print(json.dumps(check(), indent=2))
