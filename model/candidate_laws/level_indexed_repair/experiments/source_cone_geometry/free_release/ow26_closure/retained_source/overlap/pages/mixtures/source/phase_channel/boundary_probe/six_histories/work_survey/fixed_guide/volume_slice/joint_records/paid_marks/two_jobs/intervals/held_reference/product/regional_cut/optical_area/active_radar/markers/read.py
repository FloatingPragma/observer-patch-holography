"""Read source-associated returns at the caller and verify their native causal fronts."""

from pathlib import Path
from runpy import run_path
from collections import Counter

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE.parents[1] / "read.py"))
Front = run_path(str(HERE / "front.py"))["Front"]
load = OPT["load"]
OPS = bytes(i % 8 for i in range(256))


def words(book):
    return {int(h): bytes.fromhex(data) for h, data in book.items()}


def first(page, bit, incoming, positive):
    return next(
        (
            k
            for k, b in enumerate(page)
            if (b % 8 >= 3) == incoming and bool((b // 8) & bit) == positive
        ),
        None,
    )


def receipt_credit(front, home, idx):
    return front.local[home][idx][2]


def check_traffic(new, old):
    assert new.keys() == old.keys()
    assert all(page.translate(OPS) == old[h].translate(OPS) for h, page in new.items())


def marked_trial(row, front, base, i, j, gate, dwell, mode):
    raw = words(row["words"])
    check_traffic(raw, base)
    a, m = front.vertices[i], front.vertices[j]
    positive = mode == "fresh"
    mark_s = first(raw[a], 1, False, positive)
    mark_b = first(raw[m], 1, True, positive)
    mark_e = first(raw[m], 2, False, positive)
    mark_r = first(raw[a], 2, True, positive)
    marked = (mark_s, mark_b, mark_e, mark_r)
    homes = (a, m, m, a)
    dates = [
        receipt_credit(front, h, k) if k is not None else None
        for h, k in zip(homes, marked, strict=True)
    ]
    stored = (
        row["issues"][0],
        row["readings"][1],
        row["issues"][1],
        row["readings"][0],
    )
    assert dates == [None if v is None else v[1] for v in stored]
    if dwell == -2:
        assert marked == (None, None, None, None)
        return False
    if dwell == -1:
        assert mark_e is None and mark_r is None
        return False
    if positive:
        expected = front.trial(i, j, gate, dwell)
        assert marked == tuple(None if n is None else n[1] for n in expected)
    else:
        if mark_b is not None:
            assert front.local[m][mark_b][1] == a
        if mark_r is not None:
            assert front.local[a][mark_r][1] == m
    return mark_r is not None


def sky_returns(front, base, book, gate, enabled):
    new = words(book)
    check_traffic(new, base)
    caller = front.vertices[2]
    sites = [2, 0, 1, 3]
    seeds = {1: (caller, gate)} if enabled & 1 else {}
    readouts = []
    ci = first(new[caller], 1, False, True)
    for i, idx in enumerate(sites[1:], 1):
        home = front.vertices[idx]
        initial = front.first_reading(caller, home, gate) if enabled & 1 else None
        observed = first(new[home], 1, True, True)
        assert observed == (None if initial is None else initial[1])
        if enabled & (1 << i) and initial is not None:
            seeds[1 << i] = (home, receipt_credit(front, home, initial[1]))
            _, _, reply, returned = front.trial(2, idx, gate, 0)
        else:
            reply = returned = None
        assert first(new[home], 1 << i, False, True) == (
            None if reply is None else reply[1]
        )
        got = first(new[caller], 1 << i, True, True)
        assert got == (None if returned is None else returned[1])
        if got is None:
            readouts.append(None)
        else:
            assert ci is not None
            readouts.append(
                (
                    receipt_credit(front, caller, got)
                    - receipt_credit(front, caller, ci),
                    new[caller][got] % 8 - 3,
                    got,
                )
            )
    # Reconstruct every transmitted bit, including transfers outside the four readers.
    # A receipt carries its sender's knowledge at issue even if the recipient knew more.
    for h, page in new.items():
        for i, b in enumerate(page):
            if b % 8 >= 3:
                continue
            target = front.local[h][i][1]
            code = sum(
                bit for bit, (u, k) in seeds.items() if front.known[u][h, i] >= k
            )
            assert b // 8 == (base[h][i] // 8 & 16) | code
            if target is not None:
                heard = front.heard[front.local[h][i][3]][0]
                assert new[target][heard] // 8 == b // 8
    return readouts


def check():
    reference = load(HERE.parents[1] / "held.json.gz")
    chart = reference["roster"]
    vs = reference["vertices"]
    raw_sky = load(HERE / "sky.json.gz")
    all_modes = {mode: load(HERE / (mode + ".json.gz")) for mode in ("notch", "fresh")}
    assert all(
        p["vertices"] == vs and p["samples"].keys() == reference["samples"].keys()
        for p in (*all_modes.values(), raw_sky)
    )
    predictions = {
        "00": [(3, 0), (4, 1), (5, 2)],
        "01": [(3, 0), (6, 0), (5, 2)],
        "10": [(3, 0), (5, 1), (6, 0)],
        "11": [(3, 0), (6, 0), (6, 0)],
    }
    collected = {}
    product = load(HERE.parents[3] / "books.json.gz")
    measure = OPT["R"]["H"]
    panel = load(measure["JOBS"] / "jobs.json.gz")["5"]
    completed = Counter()
    for name, example in reference["samples"].items():
        bits = measure["read_specimen"](
            name, product["specimens"][name]["report"], panel
        )[0]
        source = "".join(map(str, bits))
        base = words(example["zero"])
        assert all(b // 8 == 31 for page in base.values() for b in page)
        front = Front(example["zero"], chart, vs, OPT["edges"])
        for mode, archive in all_modes.items():
            for key, row in archive["samples"][name].items():
                i, j, gate, dwell = map(int, key.split("/"))
                completed[mode] += marked_trial(
                    row, front, base, i, j, gate, dwell, mode
                )
        for key, book in raw_sky["samples"][name].items():
            gate, enabled = map(int, key.split("/"))
            seen = sky_returns(front, base, book, gate, enabled)
            if gate == 40:
                for idx, (got, wanted) in enumerate(
                    zip(seen, predictions[source], strict=True), 1
                ):
                    if enabled & 1 and enabled & (1 << idx):
                        assert got[:2] == wanted
                    else:
                        assert got is None
                if enabled == 15:
                    assert (seen[1][2] == seen[2][2]) == (source == "11")
                    collected[name] = tuple(r[1] for r in seen)
            if gate == 2:
                assert seen[0][:2] == (1, 0) and seen[1][:2] == seen[2][:2] == (3, 0)
    assert completed == {"fresh": 384, "notch": 184}
    ensembles = product["paths"]
    for family, num in (("direct", 7), ("crossed", 1), ("product", 4)):
        selected = [
            collected[n]
            for row in ensembles.values()
            for n in row[family]
            if n.endswith(" EE")
        ]
        counts = Counter(len(set(ports)) for ports in selected)
        assert 16 * counts[1] == 16 * counts[3] == len(selected) * num
        assert sum(k * v for k, v in counts.items()) == len(selected) * 2
        print(
            family,
            "one-port and three-port probabilities",
            f"{num}/16",
            "mean distinct ports 2",
        )
    print(
        "All four source words, three labelled returns, withdrawals and paid fronts reproduced."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
