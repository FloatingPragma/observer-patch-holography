"""Read only the listeners' answers for inference, then check all paid records."""

from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRED = run_path(str(HERE / "predict.py"))
LAB, OUT, ARM, ORDER, CENTRES, peers, common, rotate, one_class, dose, pattern = (
    PRED[k]
    for k in (
        "LAB",
        "OUT",
        "ARM",
        "ORDER",
        "CENTRES",
        "peers",
        "common",
        "rotate",
        "one_class",
        "dose",
        "pattern",
    )
)
priced, slot, load = (LAB[k] for k in ("priced", "slot", "load"))
SIDE = run_path(str(HERE.parent / "bridge.py"))
PILOTS = {"X": 32670739, "B": 32676965, "N": 32674307}
TRAIN = {
    "T" * t + "Z" * z + "R" * r
    for t, z, r in product(range(6), repeat=3)
    if t + z + r <= 5
}
HELD = {
    "D",
    "DD",
    "DDD",
    "X",
    "B",
    "BB",
    "N",
    "NN",
    "DDDDD",
    "XBBDD",
    "XBBBB",
    "NNX",
    "BBX",
    "BBD",
    "DDDDNNBB",
    "BBBBBBBB",
    "XXXXXXXX",
    "NNNNNNNN",
    "XDB",
    "XDBN",
    "D" * 15,
    "XB",
    "XBB",
    "BBBBB",
}


def listen(ch, row):
    v = OUT[ch]
    hit = slot(CENTRES[ch], v)
    stop = slot(PILOTS[ch], v)
    assert hit != stop
    pieces = bytes.fromhex(row["tests"][str(v)]).split(bytes([stop]))
    assert len(pieces) == 81 and not pieces[-1]
    assert all(p in (b"", bytes([hit])) for p in pieces)
    word = tuple(map(len, pieces[:-1]))
    assert sum(word) == 36 and word[:40] == word[40:]
    return word[:40]


def train(answers):
    # Only corresponding trials on matched copies identify the components.
    # The decoder sees no source labels.
    rings = {key: rotate(row) for key, row in answers.items()}
    classes = common(rings[key] for key in TRAIN)
    assert len(classes) == 45 and len(set(classes.values())) == 3
    names = {one_class(classes, rings["T" * i]): i for i in range(3)}
    assert len(names) == 3
    return {key: names[comp] for key, comp in classes.items()}


def replay(ch, group, previous, menu=TRAIN | HELD):
    pilot = PILOTS[ch]
    sites = (*ARM, pilot)
    before = priced(group["before"], sites)
    assert all(group["before"][u] == p for u, p in previous.items())
    assert all(
        n == int(u not in (CENTRES["N"], CENTRES["Z"])) for u, (n, _) in before.items()
    )
    assert set(group["batches"]) == menu
    watched = set(sites).union(*(peers(u) for u in sites))
    assert set(peers(pilot)).isdisjoint(ARM) and pilot not in {
        v for u in ARM for v in peers(u)
    }

    def paid(opening, letters, tests, book):
        hands = {u: k for u, (_, k) in opening.items()}
        stock = {u: n for u, (n, _) in opening.items()}
        heard = {u: bytearray() for u in watched}

        def issue(u):
            k = hands[u]
            v = peers(u)[k]
            assert stock[u] >= 2
            heard[u].append(k)
            heard[v].append(slot(u, v))
            hands[u] = (k + 1) % 3
            stock[u] -= 1
            if v in stock:
                stock[v] += 1

        def give(source):
            for c in source:
                stock[CENTRES[c]] += 1
            while max(stock[u] for u in ARM) > 1:
                for u in ARM:
                    while stock[u] > 1:
                        issue(u)

        give(letters)
        for _ in range(tests):
            give(ch)
            stock[pilot] += 3
            for _ in range(3):
                issue(pilot)
        assert book == {str(u): w.hex() for u, w in heard.items()}
        assert all(n == 1 for n in stock.values())
        return {u: (stock[u], hands[u]) for u in sites}

    base = paid(before, "NZDDD", 0, group["warm"])
    assert base == priced(group["opening"], sites)
    start = tuple(base[u][1] for u in ARM)
    assert start == dose(tuple(before[u][1] for u in ARM), "DDD")
    for source, row in group["batches"].items():
        entry = paid(base, source, 0, row["setup"])
        assert entry == paid(entry, "", 80, row["tests"]) == priced(row["final"], sites)
        s = dose(start, source)
        assert s == tuple(entry[u][1] for u in ARM)
        assert listen(ch, row) == pattern(s, ch)
    return start


def signed(side, previous):
    samples = {""} | {c for c in HELD if "N" not in c}
    assert side.keys() == {"held", "working"}
    answers = {}
    for key, arm in side.items():
        held = key == "held"
        assert side[key]["opening"] == previous
        assert set(arm["records"]) == samples
        refs = (
            load(HERE.parent / "bridge.json.gz")["held"]["records"]
            if held
            else load(HERE.parent / "parity.json.gz")["records"]
        )
        measure = SIDE["train"](refs, held)
        for label, row in arm["records"].items():
            SIDE["replay"](arm["opening"], row, label, held=held)
            s = measure(row)
            assert (
                answers.setdefault(label, s)
                == s
                == 3 * label.count("X") + label.count("D")
            )
    return answers


def verify(data):
    groups = data["groups"]
    assert set(groups) == set(ORDER)
    words = {
        c: {ch: listen(ch, groups[ch]["batches"][c]) for ch in ORDER}
        for c in TRAIN | HELD
    }
    decoder = train(words)
    orientation = {c: one_class(decoder, rotate(row)) for c, row in words.items()}
    assert all(orientation[k] == len(k) % 3 for k in TRAIN)
    assert all(orientation[k] == -k.count("D") % 3 for k in HELD)
    # Compare two independently reconstructed clocks across all accessible
    # positions. The signs for the circles and for the dated words are
    # chosen independently by a T grant and by a D grant respectively.
    prior = load(HERE.parent / "books.json.gz")["1/flight"]["released"]["opening"]
    starts = {replay(ch, group, prior) for ch, group in groups.items()}
    assert len(starts) == 1
    start = starts.pop()
    clock = PRED["check"](start, decoder)
    extra = load(HERE / "resolution.json.gz")
    assert set(extra) == set(ORDER)
    late = {key: {} for key in ("BBB", "DTT")}
    for ch, group in extra.items():
        assert replay(ch, group, prior, set(late)) == start
        for key, table in late.items():
            table[ch] = listen(ch, group["batches"][key])
    a = late["BBB"]["X"]
    b = late["DTT"]["X"]
    assert a[:38] == b[:38] and a[38:] == (0, 1) and b[38:] == (1, 0)
    assert [one_class(clock, q) for q in late.values()] == [3, 5]
    assert [one_class(decoder, rotate(q)) for q in late.values()] == [0, 1]
    print("L's first 38 coincide for BBB and DTT. Last two:", a[38:], b[38:])

    positions = {c: one_class(clock, row) for c, row in words.items()}
    for key, value in positions.items():
        assert value % 3 == (-orientation[key]) % 3
    s = signed(data["side"], load(HERE.parent / "parity.json.gz")["opening"])
    assert all(s[k] % 3 == positions[k] % 3 for k in s)
    # Eight copies at any one intermediate give the complete future of
    # three D, although the listeners can distinguish their setup books.
    for ch in ORDER:
        batches = groups[ch]["batches"]
        target = batches["DDD"]
        for letter in ORDER:
            other = batches[letter * 8]
            assert (
                other["tests"] == target["tests"] and other["final"] == target["final"]
            )
            assert other["setup"] != target["setup"]
    assert s["DDD"] == s["X"] == s["XB"] == s["XBB"] == 3
    assert positions["DDD"] == positions["XBB"] == 3
    assert positions["X"] == positions["B"] == 6
    assert s["BBBBB"] == s[""] == positions[""] == positions["BBBBB"] == 0
    assert positions["BB"] == 12 and positions["D"] == 1
    assert orientation["D"] == 2 and orientation["BB"] == 0
    trio = ["DDDDD", "XBBDD", "XBBBB"]
    assert [s[k] for k in trio] == [5, 5, 3]
    assert [s[k] + k.count("B") / 2 for k in trio] == [5, 6, 5]
    assert [positions[k] for k in trio] == [5, 5, 0]
    assert [orientation[k] for k in trio] == [1, 1, 0]
    print(
        "Three clocked copies for",
        len(TRAIN),
        "training and",
        len(HELD),
        "held preparations.",
    )
    print("Common answers: circles 3, dated 15, dated and two earlier settings 3.")
    print("input        integer    dated    circular")
    for k in ("", "D", "B", "X", "BB", "DDD", "XB", "XBB", *trio, "B" * 8, "X" * 8):
        print(f"{k or 'blank':12s} {s[k]:5d} {positions[k]:8d} {orientation[k]:10d}")
    values = json.loads((HERE / "replay.json").read_text())
    assert values["id"] == "three-listeners" and values["rows"] == ["OW-01", "OW-12"]
    assert [[v["value"] for v in row["values"]] for row in values["frames"]] == [
        ["56", "15", "3"],
        ["5, 5, 3", "1, 1, 0"],
        ["Gap", "Hit", "15"],
        ["3", "2", "0"],
    ]
    return words


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify(load(HERE / "books.json.gz"))
