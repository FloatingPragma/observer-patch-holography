"""Match ordinary receipts and test native peer reports without a common time axis."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
DIGEST = "18a5e66da137daaf801cf69d478a190926d5b8d1498f5ddb62d898e3b5c44a5d"


def tick(event):
    return event["clock"]["credit"]


def journal(row, home):
    return row["journals"][str(home)]


def tail(row, home):
    return journal(row, home)[row["cuts"][str(home)]+1:]


def stamps(row, pair, home):
    return row["marks"][pair][str(home)]


def ticket(row, sender, ordinal):
    source, target = journal(row, sender), journal(row, 18)
    sent, = [e for e in source if e["kind"] == "debit" and
             e["peer"] == target[0]["owner"] and e["contact"][2] == ordinal]
    got, = [e for e in target if e.get("contact") == sent["contact"]]
    assert got["kind"] == "credit" and got["peer"] == source[0]["owner"]
    return tick(sent), tick(got)


def check_journals(row, roster):
    for key, events in row["journals"].items():
        u = int(key)
        credit = 0
        assert events[0]["kind"] == "opening"
        for i, e in enumerate(events[1:], 1):
            credit += e["kind"] == "credit"
            assert (e["version"], e["previous"], tick(e)) == (i, i-1, credit)
        raw = bytes.fromhex("".join(w.get(key, "") for w in row["words"]))
        for op, e in zip(raw, tail(row, u), strict=True):
            v = roster[u][op >= 3][op % 3]
            assert e["kind"] == ("credit" if op >= 3 else "debit")
            if str(v) in row["journals"]:
                assert e["peer"] == journal(row, v)[0]["owner"]
        for pair, report in row["marks"].items():
            if key in report:
                assert key in pair.split("/")
                assert len(report[key]) == sum(op >= 3 for op in raw)
                assert sorted(report[key]) == report[key]


def read_paths(row, expected, donor, emit, roster, sink):
    paths = []
    for u, word in zip((donor, 7 if emit else None, 20), row["words"], strict=True):
        if u is None:
            assert not word
            paths.append([])
            continue
        path, _ = F["R"]["route"](u, word, roster, sink)
        # Read net outward payment from neighbours alone at the funded register.
        balance = 0
        for key, tape in word.items():
            v = int(key)
            if v == u:
                continue
            for op in bytes.fromhex(tape):
                if roster[v][op >= 3][op % 3] == u:
                    balance += 1 if op >= 3 else -1
        assert balance == 1
        paths.append(path)
    assert paths == expected["paths"]
    for key, start in expected["launch"].items():
        cut = row["cuts"][key] + len(bytes.fromhex(row["words"][0].get(key, "")))
        assert tick(row["journals"][key][cut]) == start
    return paths


def entry(path):
    return [u for u, v in zip(path, path[1:]) if v == 18]


def triples(path):
    return Counter(zip(path, path[1:], path[2:]))


def edges(path):
    return Counter(zip(path, path[1:]))


def compare(rows, routes):
    a, b = [rows[f"21-{u}-1"] for u in (33, 52)]
    for h in (7, 9, 16):
        assert journal(a, h) == journal(b, h)
    assert journal(a, 18)[:a["cuts"]["18"]+1] == journal(b, 18)[:b["cuts"]["18"]+1]
    first = []
    for i, row in enumerate((a, b)):
        prep, signal, ref = routes[f"21-{(33,52)[i]}-1"]
        assert not set(prep) & {7, 9, 16, 18}
        assert signal[:4] == [7, 16, 33, 52] and ref[:3] == [20, 9, 18]
        assert entry(signal) == ([7, 9, 35], [9, 35, 7])[i]
        assert signal.index(18) == (7, 45)[i]
        back = signal.index(7, 1)
        assert back == (6, 80)[i] and signal[back-1] == 16
        first.append(signal[:back+1])
        # Identify the issues by their contact keys, not just their arrival ranks.
        # Each interior receipt funds the next issue on this isolated release.
        positions = [k for k, (v, w) in enumerate(zip(signal, signal[1:]))
                     if v in (7, 9) and w == 18]
        assert positions == ([6, 50] if not i else [44, 80])
        assert entry(signal[positions[0]:positions[1]+1]) == ([7] if not i else [9, 35])
        for h, number in ((7, 54), (9, 26)):
            sends = [e for e in tail(row, h) if e["kind"] == "debit" and
                     e["peer"] == journal(row, 18)[0]["owner"]]
            assert sends[0]["contact"][2] == number
        assert [tick(e) for e in tail(row, 18) if e["kind"] == "credit"][:3] == [104,105,106]
        assert [tick(e) for e in tail(row, 18) if e["kind"] == "credit"] == [104, 105, 106, 107]
        assert tail(row, 7)[0]["grantsSincePrevious"] == [1]
        assert [tick(e) for e in tail(row, 7)[:2]] == [140, 141]
        # Measure the relay's first choice locally, without the route or the receiver.
        inbox = tail(row, 52)
        j = next(j for j,e in enumerate(inbox) if e["kind"] == "credit")
        assert inbox[j]["peer"] == journal(row, 33)[0]["owner"]
        assert tick(inbox[j]) == 66 and inbox[j+1]["kind"] == "debit"
        early = int(inbox[j+1]["peer"] == journal(row, 33)[0]["owner"])
        assert early == 1-i and signal[4] == (33 if early else 79)
        # Align 33 to its own receipt from 16. Only then compare the two reports at 18.
        start = next(e for e in tail(row, 33) if e["kind"] == "credit"
                     and e["peer"] == journal(row, 16)[0]["owner"])
        assert tick(start) == 83+i
        direct = stamps(row, "18/7", 18)[0]
        via = stamps(row, "18/33", 18)[0]
        assert via == 84 and direct-140 == via-tick(start) == early == int(back < signal.index(18))
        # Extension beyond the registered first receipt, keeping the two offsets fixed.
        one = [t-140 for t in stamps(row, "18/7", 18)]
        two = [t-tick(start) for t in stamps(row, "18/33", 18)]
        assert one == two == ([1, 1, 1, 1] if early else [0, 0, 1, 1])
        assert stamps(row, "18/7", 7) == [103+2*i, 106]
        assert signal[back-2:back+2] == [33, 16, 7, 18]
        assert stamps(row, "16/7", 7)[0] == 127
        assert stamps(row, "16/7", 16) == [140, 140]
        assert ticket(row, 7, 53) == (139, 103) and ticket(row, 9, 25) == (73, 100)
        assert ticket(row, 7, 54) == (141, (104, 106)[i])
        assert ticket(row, 9, 26) == (76, (105, 104)[i])
        assert ticket(row, 9, 27) == (79, 107)
    # The two preparations have a common tail after one extra contact.
    assert routes["21-52-1"][0] == [52]+routes["21-33-1"][0]
    for h in (7, 9):
        for row in (a, b):
            assert all("latestForeignCredit" not in e for e in journal(row, h))
    x, y = (routes[f"21-{u}-1"][1] for u in (33, 52))
    assert edges(x) == edges(y) and (triples(x)-triples(y)).total() == 10
    short, long = first
    assert edges(short) <= edges(long) and (edges(long)-edges(short)).total() == 74
    assert triples(short)-triples(long) == Counter({(33, 52, 33): 1})
    extra = triples(long)-triples(short)
    assert extra.total() == 75 and extra[33,52,79] and extra[79,52,33]
    for u, emit in ((None, 1), (None, 0), (33, 0), (52, 0)):
        key = f"21-{u}-{emit}"
        _, signal, ref = routes[key]
        assert not entry(signal) and entry(ref)[0] == 9
        assert stamps(rows[key], "18/7", 18)[0] == 139


def opening_checks(rows, routes):
    for u in (4, 184, 50):
        row = rows[f"1-{u}-1"]
        _, signal, ref = routes[f"1-{u}-1"]
        assert not set(signal + ref) & {4, 184, 50}
        assert entry(ref)[0] == 9
        assert journal(row, 18) == journal(rows["1-4-1"], 18)
        assert journal(row, 7) == journal(rows["1-4-1"], 7)
        reports = stamps(row, "18/7", 18)
        first = next(i for i, stamp in enumerate(reports, 56) if stamp >= 97)
        assert (first, entry(signal)[0]) == ((56, 35) if u == 4 else (57, 7))
        assert reports[-1] == 98 and len(reports) == 3
        assert all(v < 97 for v in stamps(rows[f"1-{u}-0"], "18/7", 18))
    assert stamps(rows["1-14-0"], "18/7", 18) == [97, 99, 99]
    assert stamps(rows["1-4-1"], "18/7", 18) == [97, 98, 98]


def main(extra=None):
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    old = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    pred = json.loads((HERE / "forecast.json").read_text())
    assert pred == F["predict"]() and pred.keys() == data.keys()
    total = 0
    all_routes = {}
    for label, rows in data.items():
        roster = {int(k): v for k, v in old[label]["roster"].items()}
        assert rows.keys() == pred[label].keys()
        routes = {}
        for key, _, donor, emit in F["trials"](label):
            check_journals(rows[key], roster)
            paths = read_paths(rows[key], pred[label][key], donor, emit, roster, old[label]["sink"])
            total += sum(len(path)-1 for path in paths if path)
            routes[key] = paths
        compare(rows, routes)
        all_routes[label] = routes
        if label == F["LONG"]:
            opening_checks(rows, routes)
        print(label, "direct and via 33 agree, ordered arrivals reverse")
    if extra:
        extra(data, all_routes)
    print(sum(map(len, data.values())), "continuations,", total, "transfers after the archived cuts")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
