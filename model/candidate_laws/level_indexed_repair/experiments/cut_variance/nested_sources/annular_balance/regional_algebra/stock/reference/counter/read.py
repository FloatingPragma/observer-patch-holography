"""Read the fixed-reference completion count from two measured signal counts at 0."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STOCK = HERE.parents[1]
ANN = STOCK.parents[1]
# Positive signals, including one paid report at zero elapsed source credits.
COUNTS = {(2, 1): 3, (3, 1): 2, (4, 5): 2,
          (1, 1): 1, (2, 2): 1, (3, 2): 1, (2, 5): 1,
          (3, 5): 1, (4, 4): 1, (3, 4): 1}


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def measure(events, initial):
    """Read only 0's issue/receipt book and its own initial credit."""
    assert all(direction == "in" for direction, _, _ in events)
    peers = [peer for _, peer, _ in events]
    a, b = (i for i, peer in enumerate(peers) if peer == 3)
    signals = peers[a+1:b]
    assert all(peer in (5, 7) for peer in signals)
    return ((signals.count(5), signals.count(7)), (initial+a+1, initial+b+1))


def collision(records, fields):
    """Find two actual preparations with equal selected data and different correct answers."""
    groups = defaultdict(list)
    for label, row in records.items():
        groups[fields(row)].append(label)
    for key, group in sorted(groups.items()):
        for index, i in enumerate(group):
            for j in group[index+1:]:
                if records[i]["width"] != records[j]["width"]:
                    return dict(pair=[i, j], reading=key, widths=[records[i]["width"], records[j]["width"]])
    return None


def run():
    cut = ANN.parents[1]
    ext = run_path(str(STOCK/"exterior/read.py"))
    raw = load(STOCK/"parity/fresh/books.json.gz")["1525"]["arms"]
    report = load(HERE/"books.json.gz")
    g = load(cut/"books-202-1500.json.gz")
    sites = {int(h): v for h, v in g["sites"].items()}
    inside = sorted(list(run_path(str(cut/"shared/measure.py"))["rims"](sites,g["sink"]))[3][0])
    assert len(raw) == 16 and raw.keys() == report["rows"].keys()
    outside = sorted(sites.keys() - set(inside))
    history, joint = {}, set()
    for label, row in raw.items():
        source = row["source"]
        history[label] = tuple(source.get(str(h), "") for h in inside)
        joint.add((history[label], tuple(source.get(str(h), "") for h in outside)))
    assert len(joint) == 16
    widths = Counter(history.values())

    records = {}
    used = set()
    for label, run in sorted(report["rows"].items()):
        source = ext["books"](raw[label]["source"])
        events = ext["events"]
        # The archived working-home books include outgoing words to the terminal sink.
        resident = {}
        discharged = 0
        for home, tape in source.items():
            retained = []
            for word, (direction, peer, _) in zip(tape, events(tape, home, sites)):
                if peer == g["sink"]:
                    assert direction == "out"
                    discharged += 1
                else:
                    retained.append(word)
            resident[home] = bytes(retained)
        assert discharged == 1 + int(label.split("/")[0]).bit_count()
        ext["check_tickets"](resident, sites)
        sealed = {}
        for station in (0, 3, 5, 7, 18):
            h = str(station)
            n = sum(d == "in" for d, _, _ in events(source.get(station,b""), station, sites))
            assert n == run["sourceEnd"][h] - report["opening"][h]
            sealed[station] = n
        row = {"width": widths[history[label]], "sourceCounts": (sealed[5],sealed[18])}
        for mode, words in run["reports"].items():
            paid = ext["books"](words)
            ext["check_tickets"](paid, sites)
            local = {h: events(paid.get(h,b""), h, sites) for h in (0,3,5,7,18)}
            pair, marks = measure(local[0],run["sourceEnd"]["0"])
            # These checks use the other books after the reading at 0 has been taken.
            for h in (5,18):
                k = 3*(1+sealed[h])
                assert len(local[h]) >= k and all(d == "out" for d,_,_ in local[h][:k])
                assert all(d == "in" for d,_,_ in local[h][k:])
                assert Counter(v for _,v,_ in local[h][:k]) == {v: k//3 for v in sites[h]["near"]}
            relay = [d for d,peer,_ in local[7] if d == "out" or peer == 18]
            received = 1+sealed[18]
            assert relay == ["in"]*received + (["out"]*(3*received) if mode == "ordinary" else [])
            assert pair == (1+sealed[5], received if mode == "ordinary" else 0)
            if mode == "ordinary":
                assert COUNTS[pair] == row["width"]
                used.add(pair)
            assert marks[1]-marks[0] == 1+sum(pair)
            row[mode] = dict(counts=pair, marks=marks, elapsed=marks[1]-marks[0])
        records[label] = row
    assert used == COUNTS.keys()
    held = collision(records, lambda r: r["hold7"]["counts"])
    erased = collision(records, lambda r: r["ordinary"]["elapsed"])
    assert held and erased
    controls = dict(held7=held, erasedPayers=erased,
                    held7ExactDates=collision(records, lambda r: (r["hold7"]["counts"], r["hold7"]["marks"])),
                    erasedPayersExactDates=collision(records, lambda r: r["ordinary"]["marks"]))
    assert controls["held7ExactDates"] and controls["erasedPayersExactDates"] is None
    weighted = {"donor": [], "parity": []}
    for label, row in records.items():
        # Exposure labels enter only after the independent reporter has made its reading.
        m, d = map(int, label.split("/"))
        value = Fraction(COUNTS[row["ordinary"]["counts"]])
        weighted["donor"].append(value**(1 if d == 3 else -1))
        even = (m.bit_count() + int(d == 3)) % 2 == 0
        weighted["parity"].append(value**(1 if even else -1))
    slopes = {name: str(prod(values)) for name, values in weighted.items()}
    assert slopes == {"donor": "1/27", "parity": "4/3"}
    return dict(controls=controls, rows=records, exp16MeanLogWidthSlope=slopes)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    data = json.dumps(run(),sort_keys=True,indent=2)+"\n"
    target = HERE/"readings.json"
    if args.record:
        target.write_text(data)
    assert data == target.read_text()
    decoded = json.loads(data)
    for key, row in decoded["controls"].items():
        print(key, row)
    print("Verified all 16 registered answers on 0's paid records.")
