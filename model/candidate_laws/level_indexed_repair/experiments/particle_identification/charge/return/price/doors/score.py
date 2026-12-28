"""Score new directed tasks on three local books and the clock that dates their return."""

from collections import Counter
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from returns import verify  # noqa: E402


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def batch(stage, roster, meter, doors, h, s, dose):
    assert stage["grants"] == [meter] * dose
    issued = list(bytes.fromhex(stage["books"].get(str(meter), "")))
    assert issued == [(h + i) % 3 for i in range(min(3, max(0, s + dose - 1)))]
    targets = [doors[k] for k in issued]
    assert set(stage["books"]) == (
        {str(meter), *map(str, targets)} if targets else set()
    )
    for v in targets:
        (word,) = bytes.fromhex(stage["books"][str(v)])
        assert 3 <= word < 6 and roster[str(v)][1][word - 3] == meter
    return targets


def stored(ref, key, name):
    case = ref["cases"][key]
    shot = case["shots"][name]
    priority, *_, cut = map(int, key.split("/"))
    stocks = Counter(ref["parked"][str(cut)])
    last = {}
    for stage in (case["setup"], shot["flight"], shot["recovery"]):
        verify(stage, ref["rosters"][priority], stocks, last)
    return stocks, last


def active(stage):
    return set(map(int, stage["books"]))


def evaluate():
    d = load(HERE / "books.json.gz")
    ref = load(HERE.parent / "books.json.gz")
    m = d["meter"]
    doors = d["doors"]
    assert doors == [32676936, 32674358, 32674400] and ref["witness"] == doors[1]
    labels = (doors[1], doors[2], doors[0])
    clock = d["clock"]
    clock_sites = {clock, d["clock_out"], *d["clock_payers"]}
    rows = {}
    for k, result in d["cases"].items():
        key, name = k.rsplit("/", 1)
        priority, x, mode, fill, cut = map(int, key.split("/"))
        roster = d["rosters"][priority]
        stock, last = stored(ref, key, name)
        h = (last[m] + 1) % 3 if m in last else 1
        s = stock[m]
        clock_credit = 0
        for delay in range(3):
            if delay:
                tick = result["ticks"][delay - 1]
                payer = d["clock_payers"][delay - 1]
                assert tick["grants"] == [payer, payer] and active(tick) <= clock_sites
                events, _ = verify(tick, roster, stock, last)
                assert events[payer, clock, 0] == 1
                assert events[clock, d["clock_out"], 0] == int(delay == 2)
                clock_credit += sum(n for (u, v, t), n in events.items() if v == clock)
            assert clock_credit == delay and stock[m] == s
            assay = result["waits"][str(delay)]
            assert assay == result["waits"]["0"]
            simultaneous = {}
            for dose, stage in enumerate(assay["batches"]):
                for target in batch(stage, roster, m, doors, h, s, dose):
                    simultaneous.setdefault(target, dose)
            current, prior = stock.copy(), last.copy()
            serial = {}
            for n, step in enumerate(assay["serial"], 1):
                assert step["grants"] == [m] and not (active(step) & clock_sites)
                events, _ = verify(step, roster, current, prior)
                for v in doors:
                    if events[m, v, 0]:
                        serial.setdefault(v, n)
            assert set(serial) == set(simultaneous) == set(doors)
        row = dict(
            batch=[simultaneous[v] for v in labels], serial=[serial[v] for v in labels]
        )
        assert row == rows.setdefault("/".join(k.split("/")[1:]), row)
        if x == 1 and mode == 1 and not cut and name == "flight":
            step = result["waits"]["0"]["serial"][1]
            b = parse_payers(step, roster, doors[2])
            assert ("in", m) in b
            if fill == 32670748:
                assert b[:2] == [("in", m), ("out", m)] and row["serial"] == [1, 2, 2]
            else:
                assert b[:2] == [("in", m), ("out", 32674407)] and row["serial"] == [
                    1,
                    2,
                    3,
                ]
    assert len(d["cases"]) == 30 and len(rows) == 15
    endpoint = {}
    for p, variants in enumerate(d["endpoint_clock"]):
        key = f"{p}/1/1/32670725/0"
        b = doors[2]
        roster = d["rosters"][p]
        case = ref["cases"][key]
        shot = case["shots"]["flight"]
        prefix = [
            pair
            for stage in (case["setup"], shot["flight"], shot["recovery"])
            for pair in parse_payers(stage, roster, b)
        ]
        assert prefix == [("in", 32674313), ("out", m)]
        for n, run in variants.items():
            stock, last = stored(ref, key, "flight")
            wait = run["wait"]
            assert wait["grants"] == [d["endpoint_pilot"]] * int(n) and m not in active(
                wait
            )
            contacts, lost = verify(wait, roster, stock, last)
            assert lost == 0
            y = parse_payers(wait, roster, b)
            extra = [v for tag, v in y if tag == "in"]
            assert extra == [d["endpoint_pilot"]] * (2 * int(n))
            table = [
                batch(stage, roster, m, doors, 1, stock[m], i)
                for i, stage in enumerate(run["batches"])
            ]
            cost = next(i for i, c in enumerate(table) if b in c)
            closed = parse_payers(run["batches"][cost], roster, b)
            assert closed == [("in", m)] and cost == 2
            hit = 1 + len(extra) + 1
            answer = dict(
                recovery_at_B_credit=1,
                extraction_at_B_credit=hit,
                elapsed_B_credits=hit - 1,
                local_meter_price=cost,
                timing_paid_contacts=sum(contacts.values()),
            )
            assert endpoint.setdefault(n, answer) == answer
    return dict(
        banks=len(d["cases"]),
        target_order=labels,
        external_clock_cuts=[0, 1, 2],
        batch_assays=450,
        serial_assays=90,
        endpoint_clock_batch_assays=20,
        physical_endpoint_clock=endpoint,
        identical_at_both_priorities=rows,
    )


def parse_payers(stage, roster, site):
    sides, order = roster[str(site)]
    return [
        ("out", sides[w]) if w < 3 else ("in", order[w - 3])
        for w in bytes.fromhex(stage["books"].get(str(site), ""))
    ]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the replay with assertions enabled")
    result = evaluate()
    path = HERE / "readings.json"
    if "--record" in sys.argv:
        path.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    else:
        assert json.loads(json.dumps(result)) == json.loads(path.read_text())
    print("560 assays verified, including the B-clock return at credits 2 and 4.")
