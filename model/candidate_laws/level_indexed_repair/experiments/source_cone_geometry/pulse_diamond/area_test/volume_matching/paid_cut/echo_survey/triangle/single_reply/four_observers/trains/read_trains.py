"""Audit tickets, relay waits and two-way reports without the settlement engine."""

from collections import defaultdict
from importlib.util import module_from_spec, spec_from_file_location
from itertools import permutations
import json
import lzma
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("four", HERE.parent / "read_four.py")
four = module_from_spec(spec)
spec.loader.exec_module(four)
LINES = list(permutations(sorted(four.FOUR), 2))
from read_probe import route  # four loads the original material probe


def recover(parts, local, tags, caller, peer, mode):
    rec, _, _, sent, received, *_ = parts
    assert len(tags) == len(rec)
    numbers = tags.translate(bytes(i & 63 for i in range(256)))
    # Infer fresh issues from just the two endpoint books.
    if mode in ("pair", "five"):
        previous = [i for i in local[caller] if rec[i][3] >= 3][8]
    else:
        previous = received[four.FOUR[caller]]
    door = {}
    fresh = {}
    arrivals = []
    h, k = caller, peer
    while True:
        send = next((i for i in local[h] if i > previous and rec[i][3] < 3
                     and (h not in door or rec[i][3] == door[h])), None)
        if send is None:
            break
        door[h] = rec[send][3]
        n = len(fresh) + 1
        fresh[send] = n
        if mode in ("pair", "five") and n % 2 == 0:
            fresh[send] |= tags[previous] & 192
        arrival = next((i for i in local[k] if rec[i][3] >= 3 and numbers[i] == n), None)
        if arrival is None:
            break
        arrivals.append((send, arrival))
        if mode == "mute":
            break
        previous = arrival
        h, k = k, h

    # Check every word. Ticket incidence has already proved acyclicity.
    # Compute waits by subtraction, without replaying the online register.
    first = {}
    last = {}
    for i, (h, _, credit, op, ticket, _) in enumerate(rec):
        if op >= 3:
            assert tags[i] == tags[sent[ticket]]
            if numbers[i] > last.get(h, 0):
                last[h] = numbers[i]
                first[h, numbers[i]] = i
            continue
        n = last.get(h, 0)
        if i in fresh:
            expected = fresh[i]
        elif not n:
            expected = 0
        else:
            origin = first[h, n]
            wait = credit - rec[origin][2]
            expected = tags[origin]
            if mode not in ("pair", "five"):
                expected ^= (wait % 2) << 7
            elif n % 2:
                modulus = 2 if mode == "pair" else 4
                value = (0, 2, 3, 1)[expected >> 6] ^ (wait % modulus)
                expected = n | (value << 6)
        assert tags[i] == expected
    assert max(numbers) == len(fresh) < 62

    def trace(send, arrival):
        # Pull the first contributing copy back one matched ticket at a time.
        route, waits = [], []
        i = arrival
        while True:
            ticket = rec[i][4]
            route.append(ticket)
            j = sent[ticket]
            if j == send:
                return tuple(reversed(route)), tuple(reversed(waits))
            i = first[rec[j][0], numbers[j]]
            assert rec[i][1] < rec[j][1]
            waits.append(rec[j][2] - rec[i][2])

    traces = [trace(*leg) for leg in arrivals]
    trips = [tuple(rec[i][:5] for i in a + b)
             for a, b in zip(arrivals[::2], arrivals[1::2])]
    answers = [tags[i] >> 6 for _, i in arrivals]
    return trips, traces, answers


def check_first(trip, earlier):
    labels = ("requestIssue", "requestReceipt", "replyIssue", "returnReceipt")
    for row, name in zip(trip, labels, strict=True):
        h, e, c, op, ticket = row
        ref = earlier[name]
        assert (h, e, c, op % 3, list(ticket)) == (
            ref["home"], ref["entry"], ref["credit"],
            ref["doorOrReceiveSlot"], ref["ticket"]
        )


def study(source, m, row, signals, first):
    sites = {int(h): site for h, site in source["sites"].items()}
    source_book = four.book(source["modes"]["location"]["runs"][str(m)]["words"])
    state = four.after_source(sites, source_book)
    # Check sequential release by a separate single-unit traversal.
    grants = [pair[(m >> i) & 1] for i, pair in enumerate(source["sourcePairs"])]
    sink, = {v for h in sites.values() for v in h["near"] if v not in sites}
    _, split = route(sites, sink, reversed(grants), detailed=True)
    assert four.after_source(sites, split) == state
    original = {h: bytes(w & 7 for w in history) for h, history in source_book.items()}
    assert (split != original) == row["changed"]
    plain = four.book(row["plain"] if "plain" in row else signals[f"{m}/blank"]["words"])
    assert all(w < 8 for book in plain.values() for w in book)
    parts = four.incidence(state, dict(sorted(plain.items())))
    local = defaultdict(list)
    for i, event in enumerate(parts[0]):
        local[event[0]].append(i)
    selected = bytes.fromhex(row["five"])
    trips, paths, values = recover(parts, local, selected, 312, 724, "five")
    result = dict(changed=row["changed"], late=0)
    if "pair" in row:
        packet = bytes.fromhex(row["pair"])
        earlier, compared, codes = recover(parts, local, packet, 312, 724, "pair")
        assert earlier == trips and compared == paths
        assert len(codes) >= 25 and codes[1::2] == codes[:len(codes) - 1:2]
        result["pair"] = codes[24:26]
    if "extension" in row:
        extension = row["extension"]
        full = dict(sorted(four.book(extension["words"]).items()))
        extended = four.incidence(state, full)
        rows = defaultdict(list)
        for i, event in enumerate(extended[0]):
            rows[event[0]].append(i)
        longer = bytes.fromhex(extension["tags"])
        for h, book in plain.items():
            assert full[h].startswith(book)
            assert all(selected[i] == longer[j] for i, j in zip(local[h], rows[h]))
        later, routes, answer = recover(extended, rows, longer, 312, 724, "five")
        assert later[:len(trips)] == trips
        assert answer[:len(values)] == values
        assert routes[:len(paths)] == paths
        if len(values) < 26:
            result["late"] = next((i + 1 for i, end in enumerate(extension["ends"])
                                   if len(later) >= 13 and later[12][-1][1] <= end), None)
        values = answer
        paths = routes
    result["values"] = values[:25:2]
    result["sequence"] = tuple(paths[:25:2])
    if len(paths) >= 25:
        result["path"] = paths[24]
    result["echoes"] = values[1:26:2]
    assert values[1::2] == values[:len(values)-1:2]
    if "joint" not in row:
        return result

    # In the design opening the ninth credit identifies the original trigger.
    assert [i for i in local[312] if parts[0][i][3] >= 3][8] == parts[4][four.FOUR[312]]
    result.update(calls={}, routes={}, ends={}, parity={})
    for key, raw in row["joint"].items():
        h, k = map(int, key.split("/"))
        tags = bytes.fromhex(raw)
        calls, routes, values = recover(parts, local, tags, h, k, "parity")
        if (h, k) == (312, 724):
            assert calls == trips and paths == routes
        if h == 312 and k in (564, 724):
            assert values[24] in (0, 2)
            result["parity"][k] = values[24] // 2
        if "mute" in row:
            mute = bytes.fromhex(row["mute"][key])
            assert not recover(parts, local, mute, h, k, "mute")[0]
            check_first(calls[0], first[f"{m}/{key}"])
            result["calls"][h, k] = calls
            result["routes"][h, k] = routes[:2 * len(calls)]
            for u in four.FOUR:
                result["ends"][u, key] = plain[u], bytes(tags[i] & 63 for i in local[u])
    return result


def survey():
    data = json.loads(lzma.decompress((HERE / "trains.json.xz").read_bytes()))
    signals = four.load(HERE.parent / "signals.json.gz")
    first = json.loads((HERE.parent / "records.json").read_text())
    studies = {}
    for seed in (1501, 1499, 1500):
        root = four.CUT / "nested_sources" if seed == 1501 else four.CUT
        source = four.load(root / f"books-202-{seed}.json.gz")
        assert source["sourcePairs"] == [[0, 3], [2, 9], [4, 13], [6, 1]]
        for m in range(16):
            studies[seed, m] = study(source, m, data[f"{seed}/{m}"], signals, first)
    held = json.loads(lzma.decompress((HERE / "held.json.xz").read_bytes()))
    assert held["source"]["sourcePairs"] == source["sourcePairs"]
    for m in range(16):
        studies[1502, m] = study(held["source"], m, held[f"1502/{m}"], signals, first)
    a, b = studies[1501, 10], studies[1501, 11]
    assert a["ends"] == b["ends"] and a["calls"] == b["calls"]
    assert set(a["calls"]) == set(LINES)
    return studies
