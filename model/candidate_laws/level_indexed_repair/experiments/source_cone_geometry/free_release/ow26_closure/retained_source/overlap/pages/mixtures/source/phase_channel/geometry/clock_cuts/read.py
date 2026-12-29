"""Replay local bilateral words, both original clocks and the registered return surveys."""

from collections import Counter, defaultdict, deque
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
TRACE = run_path(str(HERE.parent / "read.py"))["TRACE"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def replay(setup, observed):
    """A sender's paid issue queues its latest dates on that directed contact."""
    homes = setup["homes"]
    zeros = (0, 0)
    known = dict.fromkeys(homes, zeros)
    credits = Counter()
    issues = Counter()
    pending = defaultdict(deque)
    slots = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)
    masks = dict(zip(homes, setup["initialMask"], strict=True))
    pages = {h: [0] * 10 for h in homes}
    index = {h: i for i, h in enumerate(homes)}
    tapes = dict(
        zip(homes, (deque(bytes.fromhex(s)) for s in observed["journals"]), strict=True)
    )
    ports = dict(zip(homes, setup["ports"], strict=True))
    dated = setup["dated"]
    assert dated == [0, 7]
    received = defaultdict(list)
    while any(tapes.values()):
        moved = False
        for u, words in tapes.items():
            if not words:
                continue
            flag, code = divmod(words[0], 8)
            if code < 3:
                assert flag == masks[u]
                v = ports[u][0][code]
                issues[u] += 1
                if v is not None:
                    pending[u, v].append((flag, known[u], tuple(pages[u])))
            else:
                assert code < 6
                v = ports[u][1][code - 3]
                queue = pending[v, u]
                if not queue:
                    continue
                label, carried, authors = queue.popleft()
                assert label == flag
                credits[u] += 1
                new_mask = masks[u] | flag
                if new_mask != masks[u] and new_mask in slots:
                    j = slots.index(new_mask)
                    assert not pages[u][j]
                    pages[u][j] = (credits[u] << 32) | (index[u] + 1)
                masks[u] = new_mask
                pages[u] = [
                    mine or donor for mine, donor in zip(pages[u], authors, strict=True)
                ]
                merged = [
                    max(old, new) for old, new in zip(known[u], carried, strict=True)
                ]
                if u in dated:
                    merged[dated.index(u)] = credits[u]
                known[u] = tuple(merged)
                received[u].append((v, known[u], tuple(pages[u])))
            moved = True
            words.popleft()
        assert moved, "Unmatched local histories"
    assert not any(pending.values())
    for i, u in enumerate(homes):
        assert [credits[u], issues[u]] == [observed["credit"][i], observed["debit"][i]]
        assert list(known[u]) == observed["known"][i]
        assert pages[u] == observed["page"][i]
    return credits, known, received, pages, masks


def survey(setup, baseline, readings, z, w, program, mode, roster, watches):
    """On each actual issue/receipt compute local dates, echo intervals and boundary crossings."""
    homes, groups = setup["homes"], setup["groups"]
    clocks, known, _, start_pages, start_masks = readings
    clocks, known = clocks.copy(), known.copy()
    pages = {h: pp.copy() for h, pp in start_pages.items()}
    masks = start_masks.copy()
    reference = dict(zip(homes, baseline[:-1], strict=True))
    offset = {h: clocks[h] - reference[h] for h in homes}
    stages = [(i, z, shot) for i, shot in enumerate(program["launches"], 1)]
    stages.insert(0 if mode == "early" else len(stages), (0, 25, program["pilot"]))
    relays = [groups[0][2], groups[1][1]]
    echo = [None, None]
    signed = []
    crossings = {}
    spread = []
    for (launch, payer, shot), calibrated in zip(stages, watches, strict=True):
        ray = TRACE(payer, shot["words"], roster)
        tally = [0, 0]
        local = []
        visits = {}
        departure = clocks[z]
        start = 0
        for hop, (u, v) in enumerate(zip(ray, ray[1:]), 1):
            for i, region in enumerate(groups):
                tally[i] += (u in region) != (v in region)
            if v is None:
                assert hop == len(ray) - 1
                continue
            clocks[v] += 1
            local.append((u, v, clocks[v] - offset[v]))
            merged = [max(a, b) for a, b in zip(known[v], known[u], strict=True)]
            if v in setup["dated"]:
                merged[setup["dated"].index(v)] = clocks[v]
            known[v] = tuple(merged)
            # All emissions start with the prepared masks. A new paired label would create a fresh original.
            union = masks[v] | masks[u]
            assert union == masks[v] or union not in (
                3,
                5,
                9,
                17,
                6,
                10,
                18,
                12,
                20,
                24,
            )
            masks[v] = union
            pages[v] = [
                mine or donor for mine, donor in zip(pages[v], pages[u], strict=True)
            ]
            if v in (z, w, relays[1]):
                spread.append((v, clocks[v], known[v], u, tuple(pages[v]), launch))
            if v in relays:
                visits.setdefault(v, clocks[v])
            if v == z:
                for i, h in enumerate(relays):
                    if launch and echo[i] is None and h in visits:
                        echo[i] = (launch, departure, clocks[z], visits[h], hop - start)
                visits.clear()
                start, departure = hop, clocks[z]
        assert shot["clocks"] == [clocks[z], clocks[w], clocks[25]]
        assert calibrated == [
            [clocks[v], list(known[v]), pages[v]] for v in (z, w, relays[1])
        ]
        signed.append((ray, tuple(local), shot["words"]))
        crossings[launch] = tally
    return signed, crossings, echo, spread


def main():
    cuts = load(HERE / "cuts.json.gz")
    probes = load(HERE.parent / "books.json.gz")
    for width, cut in cuts.items():
        setup, rows = cut["setup"], cut["shots"]
        homes, groups, hubs = (setup[k] for k in ("homes", "groups", "hubs"))
        (z,) = [h for h in homes if str(h).endswith("364096")]
        case = probes[width]
        w = case["w"]
        base = rows["00/00"]
        old = base["observed"]
        classes = {}
        summaries = {}
        forecast = {}
        pilot = {}
        assert set(rows) == set(case["rows"]) and len(rows) == 16
        for key, shot in sorted(rows.items()):
            s, x = key.split("/")
            weights = tuple(int(a) + int(b) for a, b in zip(s, x, strict=True))
            obs = shot["observed"]
            if weights in classes:
                assert obs == classes[weights]
            else:
                classes[weights] = obs
            assert shot["continuation"] == base["continuation"]
            assert shot["continuation"]["quiet"] == 2
            readings = replay(setup, obs)
            counts, carries, during, _, _ = readings
            for i, h in enumerate(homes):
                d_credit = sum(
                    k for k, group in zip(weights, groups, strict=True) if h in group
                )
                d_debit = sum(
                    3 * k for k, hub in zip(weights, hubs, strict=True) if h == hub
                )
                assert [
                    obs["credit"][i] - old["credit"][i],
                    obs["debit"][i] - old["debit"][i],
                ] == [d_credit, d_debit]
                assert (obs["journals"][i] != old["journals"][i]) == bool(
                    d_credit or d_debit
                )
            assert all(carries[h] == (6, 9 + weights[0]) for h in (z, w))
            arrivals = tuple(
                next(
                    (n, u)
                    for n, (u, mark, _) in enumerate(during[h], 1)
                    if mark[1] == 9 + weights[0]
                )
                for h in (z, w)
            )
            assert [(n, str(u)[-6:]) for n, u in arrivals] == [
                (4, "788033"),
                (1, "364100"),
            ]
            right = groups[1][1]
            page = (2 + weights[1]) << 32 | (homes.index(right) + 1)
            first_merge = next(
                (i, u)
                for i, (u, mark, book) in enumerate(during[right], 1)
                if mark[1] == 9 + weights[0] and book[7] == page
            )
            assert (first_merge[0], str(first_merge[1])[-6:]) == (
                12 + weights[1],
                "576064",
            )
            for mode, program in case["rows"][key].items():
                signed, crossed, echoes, spread = survey(
                    setup,
                    old["credit"],
                    readings,
                    z,
                    w,
                    program,
                    mode,
                    case["roster"],
                    shot["watches"][mode],
                )
                normalized = [
                    (launch, a, b, stamp - weight, hops)
                    for (launch, a, b, stamp, hops), weight in zip(
                        echoes, weights, strict=True
                    )
                ]
                assert normalized[1] == (6, 17, 18, 14, 10)
                control = (signed, crossed, normalized)
                if key == "00/00":
                    forecast[mode] = control
                    pilot[mode] = crossed
                else:
                    assert control == forecast[mode]
                # Check what Z and W themselves can actually read, including all ten pages.
                marker = tuple(
                    (h, i, (a, b - weights[0]), u, pages, launch)
                    for h, i, (a, b), u, pages, launch in spread
                    if h in (z, w)
                )
                first = next(
                    (i, mark, book)
                    for h, i, mark, _, book, n in spread
                    if h == right and n == 6
                )
                left_base = 15 if width == "5" and mode == "early" else 12
                assert first[0] == 14 + weights[1] and first[2][7] == page
                assert first[1][1] == left_base + weights[0]
                if key == "00/00":
                    summaries[mode] = marker
                else:
                    assert marker == summaries[mode]
                assert [sum(p[i] for p in crossed.values()) for i in range(2)] == [
                    {"3": 45, "5": 49}[width],
                    22,
                ]
        assert set(classes) == {(left, right) for left in range(3) for right in range(3)}
        full = 0
        for i, h in enumerate(homes):
            clocks = {tuple(book["known"][i]) for book in classes.values()}
            assert len(clocks) in (1, 3)
            local = {
                (tuple(book["known"][i]), tuple(book["page"][i]))
                for book in classes.values()
            }
            if h in (z, w):
                assert len(local) == 3
            assert len(local) in (1, 3, 9)
            full += len(local) == 9
        assert full == {"3": 20, "5": 23}[width]
        first = next(i for i in range(1, 17) if pilot["early"][i] != pilot["late"][i])
        print(
            f"Collar {width}: {full} stations distinguish all nine sums from original pages and carried dates."
        )
        print(
            "Left and right relay returns for 00/00 (launch, Z departure/return, relay date, transfers):",
            forecast["late"][2],
        )
        print(
            "First changed boundary crossing counts:",
            first,
            pilot["late"][first],
            pilot["early"][first],
        )
        for mode, events in summaries.items():
            first_seen = [next(e for e in events if e[0] == h) for h in (z, w)]
            assert [e[1] for e in first_seen] == [10, 2]
            print(
                mode,
                "Z and W acquire or retain comparison dates (zero source/message):",
                [mark for _, _, mark, _, _, _ in first_seen],
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
