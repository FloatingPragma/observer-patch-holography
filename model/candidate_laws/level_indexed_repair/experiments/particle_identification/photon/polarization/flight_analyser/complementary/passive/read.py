"""Verify both books, the carried pages, passive transmission and the turn bound."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
MASKS = (1, 2, 4, 8, 14, 13, 11, 7)
PAIRS = (3, 12, 5, 10, 9, 6)
PAGE_KEYS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)


def majority(mask, reference):
    return 2 * (mask & reference).bit_count() > mask.bit_count()


def desired(mask):
    # A positive full turn sends (Z,X,Y) to (-X,Z,Y).
    z, x, y = [majority(mask, pair) for pair in PAIRS[::2]]
    return [3 if not x else 12, 5 if z else 10, 9 if y else 6]


def scores(observed):
    matches = sum(
        majority(out, axis) for mask, out in observed.items() for axis in desired(mask)
    )
    entire = sum(
        all(majority(out, axis) for axis in desired(mask))
        for mask, out in observed.items()
    )
    return matches, entire


def inspect(
    run,
    chart,
    layout,
    ring,
    path,
    source_mask,
    ref,
    a,
    b,
    mode,
    *,
    source_inks=(1, 2, 4, 8),
):
    catcher, witness = path[-1], layout["witness"]
    motor = ring[6]
    first, second = ring[4], ring[1]
    ref_donor = layout["routes"][0][1][-2]
    left = [p for p, _ in layout["routes"]]
    origins = [p[0] for p in left]
    legs = {edge for p in left for edge in zip(p, p[1:])}
    setup = [tuple(row) for row in run["prep"]]
    assert len(setup) == 3 + len(legs) and set(setup[3:]) == legs
    assert setup[1:3] == [(ring[7], second), (ref_donor, catcher)]
    if mode != "closed":
        assert setup[0] == (ring[10], first)
    else:
        assert not set(setup[0]).intersection(
            set(ring) | {v for edge in legs for v in edge} | {witness, ref_donor}
        )
    science = [motor, *path, witness]
    if mode == "closed":
        science = science[: science.index(first) + 1]
    if mode == "dark":
        science = science[:2]

    # Rebuild stocks and hands from the physical opening. During free service
    # the unique runnable station singles out the funded payment at every link.
    stock = Counter({u: 1 for u in ring[:12]})
    stock[first] = stock[second] = 0
    children = defaultdict(set)
    for child, parent in legs:
        children[parent].add(child)
    for u, branch in children.items():
        stock[u] = 2 - len(branch)
    stock.update({u: 1 for u in origins})
    stock[catcher] = 0
    stock[ref_donor] = 1
    stock[ring[0]] = int(mode != "dark")
    if mode == "closed":
        stock[setup[0][0]] = 1
    assert all(n in (0, 1) for n in stock.values())
    stock.update([*origins, setup[0][0], ring[7], ref_donor])
    local_ink = defaultdict(
        int, {u: source_mask & source_inks[i] for i, u in enumerate(origins)}
    )
    local_ink.update({setup[0][0]: a, ring[7]: b, ref_donor: ref})
    pages = defaultdict(dict)
    credit = Counter()
    journal = defaultdict(list)

    def current_books():
        return {str(u): bytes(words).hex() for u, words in journal.items() if words}

    for idx, (u, v) in enumerate(setup + list(zip(science, science[1:]))):
        if idx == len(setup):
            assert current_books() == run["ready"] and local_ink[motor] == source_mask
        if idx >= len(setup):
            assert [site for site in stock if stock[site] > 1] == [u]
        assert stock[u] >= 2
        stock[u] -= 1
        stock[v] += 1
        credit[v] += 1
        payload = local_ink[u]
        journal[u].append(8 * payload + chart[str(u)][0].index(v))
        journal[v].append(8 * payload + 3 + chart[str(v)][1].index(u))
        joined = local_ink[v] | payload
        if joined != local_ink[v] and joined in PAGE_KEYS:
            idx_pair = PAGE_KEYS.index(joined)
            assert idx_pair not in pages[v]
            pages[v][idx_pair] = [credit[v], v]
        local_ink[v] = joined
        for key, entry in pages[u].items():
            pages[v].setdefault(key, entry)
    assert current_books() == run["books"] and max(stock.values()) == 1
    for u, got in zip((catcher, witness), run["pages"], strict=True):
        assert [[k, *note] for k, note in sorted(pages[u].items())] == got

    cost, payee, out, inc, d, c = run["job"]
    assert cost == 2 - stock[witness] and (cost == 1) == (mode == "open")
    assert (
        out >> 3 == inc >> 3 == local_ink[witness] and d == 1 and c == credit[payee] + 1
    )
    assert (
        chart[str(witness)][0][out & 7] == payee
        and chart[str(payee)][1][(inc & 7) - 3] == witness
    )
    incoming = [byte >> 3 for byte in journal[catcher] if (byte & 7) >= 3]
    assert incoming == ([ref, source_mask | a | b] if mode == "open" else [ref])
    sender_pages = [[k, *note] for k, note in sorted(pages[path[-2]].items())]
    assert run["arriving_pages"] == (sender_pages if mode == "open" else [])
    return incoming[-1] if mode == "open" else None


def recoverable(arms, catcher, witness, level):
    """Optimal discrimination of two equally likely pole preparations."""
    for f in PAIRS:
        for a, b in ((0, 0), (1, 2), (2, 1)):
            groups = defaultdict(set)
            for s in MASKS:
                run = arms[f"{s}/{f}/{a}/{b}/open"]
                view = [
                    run["books"][str(catcher)],
                    run["books"][str(witness)],
                    run["pages"],
                    run["arriving_pages"],
                    run["clocks"],
                    run["job"],
                ]
                groups[json.dumps(view)].add(s)
            merged = {frozenset(g) for g in groups.values() if len(g) > 1}
            expected = {frozenset((1, 2))}
            if level == 202:
                expected.add(frozenset((13, 14)))
            assert merged == (expected if a else set())
            # Each mark is equally weighted within its pole. With equal pole
            # priors each of the eight marks has total weight 1/8.
            counts = []
            for axis in PAIRS[::2]:
                score = 0
                for g in groups.values():
                    plus = sum(majority(s, axis) for s in g)
                    score += max(plus, len(g) - plus)
                counts.append(score)
            cross = 6 if level == 202 else 7
            assert counts == ([8, cross, cross] if a else [8, 8, 8])


def main():
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    layouts = json.loads((HERE.parent / "layouts.json").read_text())
    assert (
        set(raw)
        == set(layouts)
        == {f"{level}/{t}" for level, t in product((1, 202), (22, 152))}
    )
    for key, data in raw.items():
        level, shot = map(int, key.split("/"))
        name = "small.json.gz" if level == 1 else "books.json.gz"
        ring = json.loads(gzip.decompress((OLD["STATIC"] / name).read_bytes()))["sites"]
        path = [ring[i] for i in OLD["UPSTREAM"]["READ_PATHS"](name)[0]["far/0"][shot]]
        layout = layouts[key]
        chart, arms = data["chart"], data["arms"]
        transmitted = {}
        assert len(arms) == 528
        for s, f, a, b in product(MASKS, PAIRS, (0, 1, 2), (0, 1, 2)):
            modes = ("open", "closed", "dark") if (a, b) == (1, 2) else ("open",)
            for mode in modes:
                run = arms[f"{s}/{f}/{a}/{b}/{mode}"]
                output = inspect(run, chart, layout, ring, path, s, f, a, b, mode)
                if mode == "open":
                    assert transmitted.setdefault((a, b, s), output) == output
        assert scores({s: transmitted[0, 0, s] for s in MASKS}) == (16, 0)
        assert scores({s: transmitted[1, 2, s] for s in MASKS})[1] == 1
        # Require an answer that the catcher and witness can tell from local
        # records even when their whole ordinary event books agree.
        decoded = Counter()
        for s, f in product(MASKS, PAIRS):
            left, right = [arms[f"{s}/{f}/{a}/{b}/open"] for a, b in ((1, 2), (2, 1))]
            for i, u in enumerate((path[-1], layout["witness"])):
                assert (
                    left["books"][str(u)] == right["books"][str(u)]
                    and left["job"] == right["job"]
                )
                decoded[i] += left["pages"][i] != right["pages"][i]
            if s in (4, 8) and f == 12:
                for plate, run in zip((1, 2), (left, right), strict=True):
                    writer, date = (ring[3], 1) if shot == 22 else (ring[0], 2)
                    assert [PAGE_KEYS.index(s | plate), date, writer] in run["pages"][0]
                    assert [PAGE_KEYS.index(s | plate), date, writer] in run["pages"][1]
        assert decoded == {0: 12, 1: 12}
        recoverable(arms, path[-1], layout["witness"], level)
        print(
            f"{key}: 432 transmissions, 48 stopped releases, 48 dark controls; order-separated page pairs at catcher and witness {dict(decoded)}."
        )
    possibilities = [scores({s: s | m for s in MASKS}) for m in range(32)]
    assert (
        max(n for n, _ in possibilities) == 16 and max(n for _, n in possibilities) == 1
    )
    print(
        f"Any common passive union passes at most {Fraction(16, 24)} of the desired full-turn pole tests; at most 1/8 inputs have all three desired signs."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
