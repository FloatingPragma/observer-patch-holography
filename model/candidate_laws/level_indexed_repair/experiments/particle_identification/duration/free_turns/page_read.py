"""Audit the two peer clocks and reconstruct the page that reaches 44."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
K = run_path(str(HERE / "clock_read.py"))
M, C = K["M"], K["C"]
STAMP = (163 << 32) + 6  # author 5, receipt 163
SELF = (76 << 32) + 45  # author 44, receipt 76


def plain(raw):
    return {k: bytes(op & 7 for op in bytes.fromhex(word)).hex() for k, word in raw.items()}


def together(first, second):
    return {k: bytes.fromhex(first.get(k, "")+second.get(k, "")) for k in first.keys() | second.keys()}


def decode(chart, packet, start, width):
    """Topologically replay the relevant pair page, labels and latest new mark of 0.

    Two chronological lists at each contact identify a payment. Use no scheduler.
    Store the sender's values at issue, before any later receipt there.
    """
    raw = together(packet["prior"], packet["later"])
    credits = start["credits"]
    incoming = {}
    for (u, v), pairs in C["tickets"](chart, {k: bytes(x & 7 for x in tape).hex()
                                              for k, tape in raw.items()}).items():
        for i, j in pairs:
            incoming[v, j] = u, i
    initial = {5: 1, 0: 2, 14: 4 if width == 3 else 0}
    next_index = Counter()
    # stamp0 is zero until a post-cut receipt at 0 can have reached this point.
    sent, local, events = {}, {}, {}
    at5, at44 = [], []
    todo = {int(k) for k in raw}
    while todo:
        progress = False
        for u in tuple(todo):
            tape = raw[str(u)]
            j = next_index[u]
            bits, page, stamp0, credit = local.get(u, (initial.get(u, 0), 0, 0, credits[u]))
            while j < len(tape):
                word = tape[j]
                if (word & 7) < 3:
                    assert word >> 3 == bits
                    sent[u, j] = bits, page, stamp0
                else:
                    source = incoming[u, j]
                    if source not in sent:
                        break
                    mask, carried, mark = sent[source]
                    assert word >> 3 == mask
                    credit += 1
                    joined = bits | mask
                    if bits != joined and joined == 3:
                        assert page == 0
                        page = (credit << 32) + u + 1
                    if not page:
                        page = carried
                    bits = joined
                    stamp0 = credit if u == 0 else max(stamp0, mark)
                    if u == 5:
                        at5.append((source[0], stamp0))
                    if u == 44 and source[0] == 27:
                        at44.append((j, mask, page, carried, stamp0))
                    if u in (5, 12, 27, 44):
                        events[u, j] = page
                j += 1
                progress = True
            if j == len(tape):
                todo.remove(u)
            next_index[u] = j
            local[u] = bits, page, stamp0, credit
        assert progress
    assert {k: local.get(int(k), (0, 0))[1] for k in packet["pages"]} == packet["pages"]
    assert len(packet["reads"]) == min(2, len(at44))
    offset = credits[44] + start["debits"][44]
    for (pos, last, value), (j, *_) in zip(packet["reads"], at44):
        assert pos == offset+j+1 and last >= pos
        assert events[44, last-offset-1] == value
    return at5, at44


def paths(chart, books, fit, units):
    edges = list(K["charge"](chart, books, 10))
    full = K["ROUTES"][12]
    hits = []
    for m, route in ((6, full[:10]+full[12:]), (7, full)):
        terms = K["trace"](edges, route)
        if None not in terms:
            assert all(K["equal"](fit, terms, unit, m) for unit in units)
            hits.append(m)
    assert len(hits) <= 1
    return hits[0] if hits else None


def inspect(chart, trial, page_data, key, width):
    packet = page_data["cases"][str(width)][key]
    assert plain(packet["prior"]) == plain(trial["prior"]["books"])
    assert plain(packet["later"]) == plain(trial["trial"]["books"])
    at5, at44 = decode(chart, packet, page_data, width)
    # A previous mark cannot exceed 0's credit at the cut.
    assert [mark if mark > 156 else 0 for mark in trial["marks"][1]] == [t for _, t in at5]
    return at5, at44


def main():
    chart, panels = K["purchases"]()
    fit, at44, at14, _ = K["calibrate"](chart, panels)
    past = set(M["past"](chart, panels["6"]["10"]["books"], (27, 44, 2)))
    peer = C["R"]["load"]("peer.json.gz",
                          "15ac7cdcd3be696cd5423ec882d6e04e094e423c7a7328daa042729f58d58950")
    pages = C["R"]["load"]("clock_pages.json.gz",
                           "1dda5d193be1d3b36f8a581866ac2d61bd27f68703659bc3d7a5dad8964d9794")
    for v, ports in M["read_chart"](peer).items():
        assert chart.setdefault(v, ports) == ports
    expected = {f"{i}/{z}" for z in M["learn"](chart, panels)[0] for i in (21, 61)}
    assert expected == peer["cases"].keys()
    assert all(expected == panel.keys() for panel in pages["cases"].values())
    assert peer["cases"]["21/61"] == peer["cases"]["61/21"]
    assert [pages["credits"][i] for i in (0, 5, 44)] == [156, 161, 73]
    primary, outside, wrong, marks = Counter(), Counter(), [], Counter()
    for key, trial in peer["cases"].items():
        buyers = Counter(map(int, key.split("/")))
        pre, later = trial["prior"], trial["trial"]
        assert {u: n for u, _, n in pre["grants"]} == buyers
        for u, cut, _ in pre["grants"]:
            assert cut == pages["credits"][u] + pages["debits"][u]
        assert later["purchase"] == [10, 182+len(pre["books"].get("10", ""))//2, 6]
        protected = past.isdisjoint(set(buyers) | set(map(int, pre["books"])))
        both = together(pre["books"], later["books"])
        prefix = [(chart[44][1][(t & 7)-3], t >> 3) for t in both["44"] if (t & 7) >= 3]
        signal = [p for u, p in prefix if u == 27]
        count = paths(chart, plain(later["books"]), fit, (at44, at14))
        _, two = inspect(chart, trial, pages, key, 2)
        five, three = inspect(chart, trial, pages, key, 3)
        seen = len(three) >= 2 and three[1][2] == STAMP
        if not protected:
            outside[count, seen] += 1
            continue
        assert [p for p, _ in prefix[:3]] == [27, 67, 27]
        assert count in (6, 7)
        short = count == 6
        primary[count] += 1
        assert (trial["marks"][1][1] > 156) == (five[1][0] == 0) == short
        assert signal[0] == 0 and signal[1] in (0, 3)
        if bool(signal[1]) != short:
            wrong.append(key)
        assert two[0][1:3] == three[0][1:3] == (0, 0)
        assert two[1][1:3] == (3, SELF)
        assert three[1][1] == 7 and seen == short
        assert three[1][2] == three[1][3] == (STAMP if short else 0)
        marks[count, three[1][-1]] += 1
        for w in ("2", "3"):
            packet = pages["cases"][w][key]
            pos, last, observed = packet["reads"][1]
            assert pos == last and observed == (two if w == "2" else three)[1][2]
        assert set(pages["cases"]["3"][key]["pages"].values()) == {STAMP if short else 0}
    assert primary == {6: 191, 7: 184}
    assert wrong == ["61/36"]
    assert outside == {(None, False): 154, (6, False): 11, (6, True): 2, (7, False): 2}
    print(primary, outside, marks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
