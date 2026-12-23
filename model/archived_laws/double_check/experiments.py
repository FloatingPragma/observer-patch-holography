"""Experiments on Double Check.

Run from the repository root:
  python -m model.archived_laws.double_check.experiments OUT.json [scale] [workers]

Every result names its level.
  substrate  which check or kept answer survives which repair (a calculation on the law)
  2a         what a named home reads from its own book on its own clock
  2b         which order of records the homes agree on
"""

import json
import math
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from .law import Sphere
from .records import Kept, Stored, question
from .screen import Screen

MEMORY = {"kept": Kept, "stored": Stored}


def wilson(k, n, z=1.96):
    if n == 0:
        return [None, None]
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    w = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return [round((c - w) / d, 4), round((c + w) / d, 4)]


# ---------------------------------------------------------------------------
# 1 · settlement from an empty memory (substrate)
# ---------------------------------------------------------------------------
def _settlement(args):
    level, seed, memory = args
    s = Sphere(level, seed=seed, memory=MEMORY[memory], record=False)
    marks, sweeps = {}, 0
    while True:
        s.sweep()
        sweeps += 1
        corners, homes = s.truth()
        fc, fh = sum(v != 1 for v in corners), sum(v != 1 for v in homes)
        if sweeps in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096):
            marks[sweeps] = (fc, fh)
        if fc == 0 and fh == 0:
            break
    fresh, asked = s.memory.fresh, s.memory.asked
    s.sweep(20)
    out = dict(sweeps=sweeps, marks=marks, fresh_to_settle=fresh, asked_to_settle=asked,
               fresh_in_20_sweeps_after=s.memory.fresh - fresh)
    if memory == "kept":
        out["kept_answers"] = int(s.memory.fixed.sum())
        out["sides"] = s.screen.n_sides
    return out


def settlement(pool, level, runs, seed, memory="kept"):
    rows = list(pool.map(_settlement, [(level, f"{seed}/{r}", memory) for r in range(runs)]))
    sweeps = [r["sweeps"] for r in rows]
    marks = {}
    for m in sorted({k for r in rows for k in r["marks"]}):
        got = [r["marks"].get(m, (0, 0)) for r in rows]
        marks[m] = [round(float(np.mean([g[0] for g in got])), 3), round(float(np.mean([g[1] for g in got])), 3)]
    out = dict(
        level="substrate", homes=20 * 4**level, runs=runs, memory=memory,
        opening="empty memory: no kept answer, no starting home, no opening sign",
        settled_runs=len(rows),
        sweeps_to_settle=dict(median=float(np.median(sweeps)), mean=round(float(np.mean(sweeps)), 1),
                              largest=int(max(sweeps))),
        mean_failed_or_open_checks_by_sweep_corners_homes=marks,
        fresh_answers_in_20_sweeps_after_settlement=int(sum(r["fresh_in_20_sweeps_after"] for r in rows)),
    )
    if memory == "kept":
        out["kept_answers_after_settlement_equal_sides"] = all(r["kept_answers"] == r["sides"] for r in rows)
        out["mean_fresh_answers_to_settle"] = round(float(np.mean([r["fresh_to_settle"] for r in rows])), 1)
    return out


# ---------------------------------------------------------------------------
# 2 · order of records (2b)
# ---------------------------------------------------------------------------
def vacuum_events(screen, sweeps, seed):
    """The events of a settled sphere. Every answer is 'unchanged', so only who answers with whom matters."""
    rng = random.Random(f"order/{seed}")
    actors = [("corner", a) for a in screen.corners] + [("home", h) for h in range(screen.n_homes)]
    last = [None] * screen.n_homes
    events = []
    for _ in range(sweeps * len(actors)):
        kind, place = rng.choice(actors)
        homes = screen.corner_homes[place] if kind == "corner" else (place,)
        parents = tuple(sorted({last[h] for h in homes if last[h] is not None}))
        events.append((kind, place, 1, False, homes, parents))
        for h in homes:
            last[h] = len(events) - 1
    return events


def _popcount(x):
    return bin(x).count("1")


def interval(events, p, q):
    """Events strictly between p and q, with the number of ordered pairs among them."""
    after = {p}
    for i in range(p + 1, q + 1):
        if any(j in after for j in events[i][5]):
            after.add(i)
    if q not in after:
        return None
    before = {q}
    for i in range(q, p, -1):
        if i in before:
            before.update(j for j in events[i][5] if j in after)
    inside = sorted((after & before) - {p, q})
    position = {x: k for k, x in enumerate(inside)}
    earlier, related = {}, 0
    for x in inside:
        bits = 0
        for j in events[x][5]:
            if j in position:
                bits |= earlier[j] | (1 << position[j])
        earlier[x] = bits
        related += _popcount(bits)
    touched = len({h for x in inside for h in events[x][4]})
    return len(inside), related, touched


def dimension_from_fraction(f):
    """Dimension of a flat causal diamond with this share of ordered pairs."""
    lo, hi = 1.0, 8.0
    target = lambda d: math.gamma(d + 1) * math.gamma(d / 2) / (2 * math.gamma(3 * d / 2))
    for _ in range(60):
        mid = (lo + hi) / 2
        if target(mid) > f:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def _order(args):
    level, sweeps, seed, spans, samples = args
    screen = Screen.icosahedral(level)
    events = vacuum_events(screen, sweeps, seed)
    rng = random.Random(f"pairs/{seed}")
    n, actors = len(events), screen.n_corners + screen.n_homes
    rows = []
    for span in spans:
        got = 0
        tries = 0
        while got < samples and tries < 40 * samples:
            tries += 1
            p = rng.randrange(n // 5, n - int(span * actors) - 1)
            q = p + int(span * actors) + rng.randrange(actors)
            out = interval(events, p, min(q, n - 1))
            if out is None or out[0] < 30:
                continue
            m, related, touched = out
            rows.append((span, m, related / (m * (m - 1) / 2), touched / screen.n_homes))
            got += 1
    # share of all pairs of events that are ordered, on a window of the run
    window = range(n // 2, n // 2 + min(2000, n // 4))
    earlier, related = {}, 0
    position = {x: k for k, x in enumerate(window)}
    for x in window:
        bits = 0
        for j in events[x][5]:
            if j in position:
                bits |= earlier[j] | (1 << position[j])
        earlier[x] = bits
        related += _popcount(bits)
    m = len(window)
    return rows, related / (m * (m - 1) / 2), len(events)


def order(pool, level, sweeps, seeds, spans, samples):
    jobs = [(level, sweeps, f"{level}/{s}", spans, samples) for s in range(seeds)]
    parts = list(pool.map(_order, jobs))
    rows = [r for part in parts for r in part[0]]
    by_span = {}
    for span in spans:
        got = [r for r in rows if r[0] == span]
        if not got:
            continue
        f = float(np.mean([r[2] for r in got]))
        by_span[str(span)] = dict(
            intervals=len(got), mean_events_inside=round(float(np.mean([r[1] for r in got])), 1),
            share_of_homes_touched=round(float(np.mean([r[3] for r in got])), 3),
            ordered_share=round(f, 4), ordered_share_sd=round(float(np.std([r[2] for r in got])), 4),
            dimension=round(dimension_from_fraction(f), 3),
        )
    return dict(
        level="2b", homes=20 * 4**level, events_per_run=parts[0][2], runs=seeds,
        order="event x precedes event y when a chain of events sharing homes leads from x to y",
        ordered_share_of_all_pairs_in_a_2000_event_window=round(float(np.mean([p[1] for p in parts])), 4),
        chain_would_give=1.0, unordered_votes_would_give=0.0,
        flat_diamond_shares={"1+1": 0.5, "2+1": round(8 / 35, 4), "3+1": 0.1},
        by_interval_length_in_sweeps=by_span,
    )


# ---------------------------------------------------------------------------
# 3 · particles (substrate and 2a)
# ---------------------------------------------------------------------------
def _prepared(level, seed, kind, memory, books=True):
    s = Sphere(level, seed=seed, memory=MEMORY[memory], record=False, books=books).prepare_settled()
    sc = s.screen
    rng = random.Random(f"pair/{seed}")
    if kind == "corner":
        graph = sc.corner_neighbours
        a = rng.randrange(sc.n_corners)
    else:
        graph = sc.neighbours
        a = rng.randrange(sc.n_homes)
    dist = sc.hops(graph)
    b = int(np.argmax(dist[a]))
    path = sc.path(graph, a, b)
    if kind == "corner":
        sides = [sc.side_between_corners(u, v) for u, v in zip(path, path[1:])]
        s.memory.reverse(question(turn=sides))
    else:
        sides = [sc.side_between_homes(u, v) for u, v in zip(path, path[1:])]
        s.memory.reverse(question(agree=sides))
    return s, dist, a, b


def _pair(args):
    level, seed, kind, memory, horizon = args
    s, dist, a, b = _prepared(level, seed, kind, memory)
    sc = s.screen
    which = 0 if kind == "corner" else 1
    truth = s.truth()
    start = [i for i, v in enumerate(truth[which]) if v == -1]
    other = [i for i, v in enumerate(truth[1 - which]) if v != 1]
    assert sorted(start) == sorted([a, b]) and not other
    # the observer: a home as far as possible from both ends
    if kind == "corner":
        far = [min(dist[a][c] for c in sc.homes[h]) + min(dist[b][c] for c in sc.homes[h]) for h in range(sc.n_homes)]
    else:
        far = [dist[a][h] + dist[b][h] for h in range(sc.n_homes)]
    observer = int(np.argmax(far))
    track = {a: a, b: b}          # current place -> starting place
    moved = {a: [], b: []}        # squared hops from the start, by sweep
    place = frozenset((a, b))     # where the two are, once the retries in progress have been answered
    history, books = [], []
    quiet_counts, most, strays = [], 2, 0
    life = None
    fresh0 = s.memory.fresh
    for sweep in range(1, horizon + 1):
        s.sweep()
        truth = s.truth()
        now = [i for i, v in enumerate(truth[which]) if v == -1]
        open_ = [i for i, v in enumerate(truth[which]) if v is None]
        strays += sum(v != 1 for v in truth[1 - which])
        most = max(most, len(now))
        if not open_:
            quiet_counts.append(len(now))
            place = frozenset(now)
        history.append(place)
        seen = s.book(observer)[which]
        books.append(frozenset(i for i, v in enumerate(seen) if v == -1))
        if not now and not open_:
            life = sweep
            break
        if len(now) == 2 and not open_:
            new, free = {}, set(now)
            for where, origin in track.items():
                near = min(free, key=lambda x: dist[where][x])
                new[near] = origin
                free.discard(near)
            if len(new) == 2:
                track = new
                for where, origin in track.items():
                    moved[origin].append((sweep, int(dist[origin][where]) ** 2))
    # how late the book is, and how well it names the places
    best = (0, -1.0)
    for lag in range(0, 80):
        pairs = [(books[i], history[i - lag]) for i in range(lag, len(history))]
        if len(pairs) < 20:
            break
        share = sum(x == y for x, y in pairs) / len(pairs)
        if share > best[1]:
            best = (lag, share)
    lag = best[0]
    found = total = explained = named = 0
    within = [0, 0, 0, 0]
    for i in range(max(lag, 40), len(history)):
        for c in history[i - lag]:
            total += 1
            found += any(dist[c][x] <= 1 for x in books[i])
            for r in range(4):
                within[r] += any(dist[c][x] <= r for x in books[i])
        recent = set().union(*history[i - 40: i + 1])
        for x in books[i]:
            named += 1
            explained += x in recent
    return dict(
        life=life, start_distance=int(dist[a][b]),
        quiet_counts_two_or_none=all(c in (0, 2) for c in quiet_counts), most_failed_at_once=most,
        other_kind_failed=strays, moved=moved,
        fresh_per_sweep=(s.memory.fresh - fresh0) / max(1, len(history)) if memory == "kept" else None,
        book_two_share=sum(len(x) == 2 for x in books) / len(books),
        book_lag=lag, book_match=best[1], found=found, total=total, explained=explained, named=named,
        within=within, names=sum(len(x) for x in books) / len(books),
        sweeps=len(history),
    )


def particles(pool, level, runs, seed, kind, memory, horizon):
    rows = list(pool.map(_pair, [(level, f"{seed}/{kind}/{r}", kind, memory, horizon) for r in range(runs)]))
    lives = [r["life"] for r in rows if r["life"] is not None]
    marks = [1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024]
    msd = {}
    for m in marks:
        got = [d for r in rows for track in r["moved"].values() for (sw, d) in track if sw == m]
        if len(got) >= 10:
            msd[m] = round(float(np.mean(got)), 3)
    xs = [m for m in msd if msd[m] > 0 and m >= 4]
    exponent = None
    if len(xs) >= 3:
        limit = 0.25 * max(r["start_distance"] for r in rows) ** 2
        xs = [m for m in xs if msd[m] < limit] or xs
        if len(xs) >= 3:
            exponent = round(float(np.polyfit(np.log(xs), np.log([msd[m] for m in xs]), 1)[0]), 3)
    still = {}
    for m in (16, 64, 256, 1024):
        if m <= horizon:
            alive = sum(1 for r in rows if r["life"] is None or r["life"] > m)
            still[m] = [alive, len(rows)]
    return dict(
        level="substrate and 2a", homes=20 * 4**level, runs=runs, memory=memory, horizon_sweeps=horizon,
        kind="reversed corners" if kind == "corner" else "odd homes",
        preparation="settled sphere, then the kept answers of two checks are reversed once. Nothing is supplied afterwards.",
        start_distance_hops=int(np.median([r["start_distance"] for r in rows])),
        substrate=dict(
            failed_checks_two_or_none_whenever_no_retry_is_pending=all(r["quiet_counts_two_or_none"] for r in rows),
            most_failed_checks_at_once=int(max(r["most_failed_at_once"] for r in rows)),
            failed_checks_of_the_other_kind=int(sum(r["other_kind_failed"] for r in rows)),
            pairs_still_present_at_sweep=still,
            met_and_vanished_within_horizon=[len(lives), len(rows)],
            median_sweeps_to_meeting=float(np.median(lives)) if lives else None,
            mean_squared_hops_from_start_by_sweep=msd,
            exponent_of_squared_hops=exponent,
            fresh_answers_per_sweep=None if rows[0]["fresh_per_sweep"] is None else round(float(np.mean([r["fresh_per_sweep"] for r in rows])), 3),
        ),
        books=dict(
            observer="one home, the farthest from both starting places, reading its own book",
            share_of_its_sweeps_with_exactly_two_failed_checks_in_the_book=round(float(np.mean([r["book_two_share"] for r in rows])), 4),
            book_lags_the_memory_by_sweeps=float(np.median([r["book_lag"] for r in rows])),
            share_of_sweeps_where_the_book_equals_the_memory_at_that_lag=round(float(np.mean([r["book_match"] for r in rows])), 4),
            failed_checks_found_in_the_book_within_one_hop=[sum(r["found"] for r in rows), sum(r["total"] for r in rows)],
            share_found_within_0_1_2_3_hops=[round(sum(r["within"][k] for r in rows) / max(1, sum(r["total"] for r in rows)), 4) for k in range(4)],
            mean_number_of_failed_checks_the_book_names=round(float(np.mean([r["names"] for r in rows])), 3),
            failed_checks_named_by_the_book_that_were_real_within_40_sweeps=[sum(r["explained"] for r in rows), sum(r["named"] for r in rows)],
        ),
    )


def _unshared(args):
    """Control: each corner owns its words, as in Return Vote. A failed corner redraws one of them."""
    seed, valence, horizon = args
    rng = random.Random(f"unshared/{seed}")
    words = [1] * valence
    words[0] = -1
    for attempt in range(1, horizon + 1):
        if math.prod(words) == 1:
            return attempt - 1
        words[rng.randrange(valence)] = rng.choice((1, -1))
    return None


def unshared(pool, runs, seed):
    lives = list(pool.map(_unshared, [(f"{seed}/{r}", 6, 10**6) for r in range(runs)]))
    return dict(
        level="substrate", control="each corner owns its words (Return Vote). A failed corner redraws one word.",
        runs=runs, mean_retries_until_it_passes=round(float(np.mean(lives)), 3),
        moved_to_a_neighbour=0, note="the failure ends where it began: nothing is handed to a neighbour",
    )


# ---------------------------------------------------------------------------
# 4 · reading a region on its boundary (2a) and open questions of a patch (substrate)
# ---------------------------------------------------------------------------
def _boundary(args):
    level, seed, memory = args
    s = Sphere(level, seed=seed, memory=MEMORY[memory], record=False).prepare_settled()
    sc = s.screen
    rng = random.Random(f"boundary/{seed}")
    home_hops = sc.hops(sc.neighbours)
    # scatter a few pairs of failed checks of both kinds
    for _ in range(3):
        a, b = rng.sample(range(sc.n_corners), 2)
        path = sc.path(sc.corner_neighbours, a, b)
        s.memory.reverse(question(turn=[sc.side_between_corners(u, v) for u, v in zip(path, path[1:])]))
        g, h = rng.sample(range(sc.n_homes), 2)
        path = sc.path(sc.neighbours, g, h)
        s.memory.reverse(question(agree=[sc.side_between_homes(u, v) for u, v in zip(path, path[1:])]))
    s.run(len(s.actors) * 2)
    votes = turns = 0
    vote_ok = turn_ok = 0
    odd_inside = [0, 0]
    undisturbed = True
    area = []
    for _ in range(12):
        centre = rng.randrange(sc.n_homes)
        radius = rng.randrange(1, max(2, int(home_hops.max()) // 3))
        inside = [h for h in range(sc.n_homes) if home_hops[centre][h] <= radius]
        inside_set = set(inside)
        count = {}
        for h in inside:
            for e in sc.home_sides[h]:
                count[e] = count.get(e, 0) + 1
        rim = sorted(e for e, c in count.items() if c == 1)
        rim_homes = sorted({h for e in rim for h in sc.side_homes[e]})
        # every home inside takes its own check and every corner that touches the region takes its vote.
        # These are the law's ordinary records. No retry is made during the reading.
        home_answers = [s.home(h) for h in inside]
        touching = sorted({c for h in inside for c in sc.homes[h]})
        corner_answers = {c: s.corner(c) for c in touching}
        # the homes and corners next to the region take their checks too, so that no
        # retry is pending on a side that touches the rim when the open questions are counted
        collar = sorted({g for c in touching for g in sc.corner_homes[c]} - inside_set)
        for g in collar:
            s.home(g)
        for c in sorted({c for g in collar for c in sc.homes[g]} - set(touching)):
            s.corner(c)
        corners_in = [c for c in touching if all(g in inside_set for g in sc.corner_homes[c])]
        before = s.truth()
        # one joint turn of the rim reads the parity of odd homes inside
        answer = s.loop("joint turn", rim, rim_homes)
        turns += 1
        turn_ok += answer == math.prod(home_answers)
        odd_inside[1] += answer == -1
        # one vote around the corners strictly inside reads the parity of reversed corners
        if corners_in:
            cut = {}
            for c in corners_in:
                for e in sc.corner_sides[c]:
                    cut[e] = cut.get(e, 0) + 1
            ring = sorted(e for e, c in cut.items() if c == 1)
            ring_homes = sorted({h for e in ring for h in sc.side_homes[e]})
            answer = s.loop("vote", ring, ring_homes)
            votes += 1
            vote_ok += answer == math.prod(corner_answers[c] for c in corners_in)
            odd_inside[0] += answer == -1
        after = s.truth()
        undisturbed = undisturbed and after == before
        if memory == "kept":
            # corners of the region from which at least one side leads outside
            outward = sum(1 for c in touching if any(e not in count for e in sc.corner_sides[c]))
            # a disc: the rim is one closed line that passes each of its corners once
            at = {}
            for e in rim:
                for c in sc.side_ends[e]:
                    at.setdefault(c, []).append(e)
            disc = all(len(v) == 2 for v in at.values())
            if disc:
                seen, c, e = 1, sc.side_ends[rim[0]][0], rim[0]
                while True:
                    c = [x for x in sc.side_ends[e] if x != c][0]
                    e = [x for x in at[c] if x != e][0]
                    if e == rim[0]:
                        break
                    seen += 1
                disc = seen == len(rim)
            area.append((len(rim), s.memory.open_questions(sorted(count)), len(inside), outward, disc))
        s.run(len(s.actors) // 2)
    return dict(votes=votes, vote_ok=vote_ok, turns=turns, turn_ok=turn_ok, undisturbed=undisturbed, area=area,
                odd_inside=odd_inside)


def boundary(pool, level, runs, seed, memory="kept"):
    rows = list(pool.map(_boundary, [(level, f"{seed}/{r}", memory) for r in range(runs)]))
    area = [a for r in rows for a in r["area"]]
    return dict(
        level="2a for the two readings, substrate for the open questions", homes=20 * 4**level, runs=runs,
        preparation="settled sphere with three pairs of failed checks of each kind, then two sweeps of the law",
        reading="the homes inside a region take their checks, then the homes on its rim answer one joint question",
        vote_around_a_region_equals_parity_of_reversed_corners_inside=[sum(r["vote_ok"] for r in rows), sum(r["votes"] for r in rows)],
        joint_turn_of_a_rim_equals_parity_of_odd_homes_inside=[sum(r["turn_ok"] for r in rows), sum(r["turns"] for r in rows)],
        regions_read_with_an_odd_count_inside_corners_homes=[sum(r["odd_inside"][0] for r in rows), sum(r["odd_inside"][1] for r in rows)],
        no_check_changed_by_these_readings=all(r["undisturbed"] for r in rows),
        patches_that_are_discs=[sum(1 for a in area if a[4]), len(area)],
        on_discs_open_questions_equal_outward_rim_corners_minus_one=[sum(1 for a in area if a[4] and a[1] == a[3] - 1),
                                                                     sum(1 for a in area if a[4])],
        discs_where_every_rim_corner_leads_outside=sum(1 for a in area if a[4] and a[3] == a[0]),
        of_those_open_questions_equal_rim_sides_minus_one=sum(1 for a in area if a[4] and a[3] == a[0] and a[1] == a[0] - 1),
        other_patches_with_that_count=[sum(1 for a in area if not a[4] and a[1] == a[3] - 1), sum(1 for a in area if not a[4])],
        rim_sides_range=[min(a[0] for a in area), max(a[0] for a in area)] if area else None,
        homes_inside_range=[min(a[2] for a in area), max(a[2] for a in area)] if area else None,
    )


# ---------------------------------------------------------------------------
# 5 · three ways on the law's own records (2a)
# ---------------------------------------------------------------------------
def _mermin(args):
    level, seed, memory, trials, resettled = args
    s = Sphere(level, seed=seed, memory=MEMORY[memory], record=True).prepare_settled()
    sc = s.screen
    rng = random.Random(f"mermin/{seed}")
    six = [a for a in sc.corners if len(sc.corner_sides[a]) == 6]
    table = {}
    ones = {k: [0, 0] for k in ("first", "second", "third")}
    by_others = {}
    unordered = True
    resettle = []
    for _ in range(trials):
        a = rng.choice(six)
        homes, sides = sc.ring(a)          # sides[i] lies between homes[i] and homes[i + 1]
        outer = []
        for h in homes:
            (o,) = set(sc.home_sides[h]) - set(sc.corner_sides[a])
            outer.append(o)
        z = {i: s.side(sides[i], "agree") for i in (1, 3, 5)}
        x = [s.side(o, "turn") for o in outer]
        setting, answer, where = {}, {}, {}
        three = [("first", 0), ("second", 2), ("third", 4)]
        rng.shuffle(three)                 # no order among the three is used
        for name, i in three:
            own = random.Random(f"setting/{seed}/{s.count}/{sides[i]}")
            setting[name] = own.choice(("agree", "both"))
            answer[name] = s.side(sides[i], setting[name])
            where[name] = len(s.events) - 1
        # the three questions share no home and nothing was recorded between them
        for u in where.values():
            for v in where.values():
                if u != v and (set(s.events[u][4]) & set(s.events[v][4]) or v in s.events[u][5]):
                    unordered = False
        product = answer["first"] * answer["second"] * answer["third"] * z[1] * z[3] * z[5]
        key = tuple(setting[n] == "both" for n in ("first", "second", "third"))
        # homes[i] has outer side outer[i]; sides[0] lies between homes[0] and homes[1]
        if key == (True, True, False):
            product *= x[1] * x[2]
        elif key == (False, True, True):
            product *= x[3] * x[4]
        elif key == (True, False, True):
            product *= x[5] * x[0]
        if sum(key) in (0, 2):
            table.setdefault(key, []).append(product)
        assert math.prod(x) == 1 or memory == "stored"
        for n in ones:
            ones[n][0] += answer[n] == 1
            ones[n][1] += 1
        others = (setting["second"], setting["third"])
        by_others.setdefault(others, [0, 0])
        by_others[others][0] += answer["first"] == 1
        by_others[others][1] += 1
        if resettled:      # the law's own repair settles the sphere again before the next trial
            resettle.append(s.settle() if memory == "kept" else _settle_stored(s))
        else:              # a newly prepared settled sphere for every trial
            s = Sphere(level, seed=f"{seed}/{len(resettle)}", memory=MEMORY[memory], record=True).prepare_settled()
            resettle.append(0)
    return dict(table={"".join("B" if b else "A" for b in k): [sum(v), len(v)] for k, v in table.items()},
                ones=ones, by_others={"/".join(k): v for k, v in by_others.items()}, unordered=unordered,
                resettle=float(np.mean(resettle)))


def _settle_stored(s):
    used = 0
    while True:
        s.sweep()
        used += len(s.actors)
        corners, homes = s.truth()
        if all(v == 1 for v in corners) and all(v == 1 for v in homes):
            return used


def mermin(pool, level, runs, trials, seed, memory, resettled=True):
    rows = list(pool.map(_mermin, [(level, f"{seed}/{r}", memory, trials, resettled) for r in range(runs)]))
    table = {}
    for r in rows:
        for k, (total, n) in r["table"].items():
            t = table.setdefault(k, [0, 0])
            t[0] += total
            t[1] += n
    mean = {k: round(t[0] / t[1], 4) for k, t in table.items() if t[1]}
    value = None
    if len(mean) == 4:
        value = round(mean["AAA"] - mean["BBA"] - mean["ABB"] - mean["BAB"], 4)
    ones = {k: [sum(r["ones"][k][0] for r in rows), sum(r["ones"][k][1] for r in rows)] for k in ("first", "second", "third")}
    by_others = {}
    for r in rows:
        for k, (hit, n) in r["by_others"].items():
            t = by_others.setdefault(k, [0, 0])
            t[0] += hit
            t[1] += n
    return dict(
        level="2a", homes=20 * 4**level, memory=memory, trials=sum(t[1] for t in table.values()),
        preparation="settled sphere. Around one six-sided corner three alternate sides are compared and the six outer sides are turned.",
        between_trials="the law's own repair settles the sphere again" if resettled else "a newly prepared settled sphere",
        settings="each of the other three sides draws its own way, 'agree' (A) or 'both' (B), and answers before any record passes between them",
        supplied="the timing of the twelve questions and the use of the way 'both', which the law never asks by itself",
        product_of_all_answers_by_settings={k: dict(mean=mean[k], trials=table[k][1]) for k in sorted(mean)},
        mermin_sum=value, bound_for_answers_that_exist_before_the_question=2,
        the_three_questions_share_no_home_and_no_record=all(r["unordered"] for r in rows),
        answer_plus_share_each_side={k: [v[0], v[1], wilson(v[0], v[1])] for k, v in ones.items()},
        first_side_plus_share_by_the_other_two_settings={k: [v[0], v[1], round(v[0] / v[1], 4)] for k, v in sorted(by_others.items())},
        mean_activations_to_settle_again=round(float(np.mean([r["resettle"] for r in rows])), 1),
    )


# ---------------------------------------------------------------------------
# 6 · delays (2a): does any record carry depth?
# ---------------------------------------------------------------------------
def _delays(args):
    level, seed, sweeps = args
    sc = Screen.icosahedral(level)
    rng = random.Random(f"delay/{seed}")
    actors = [("corner", a) for a in sc.corners] + [("home", h) for h in range(sc.n_homes)]
    reach = sc.hops(sc.corner_neighbours)
    observers = rng.sample(range(sc.n_homes), 8)
    obs_set = set(observers)
    know = np.full((sc.n_homes, sc.n_corners), -1)
    watched, rows = {}, []
    for t in range(sweeps * len(actors)):
        kind, place = rng.choice(actors)
        if kind == "home":
            continue
        homes = list(sc.corner_homes[place])
        merged = know[homes].max(axis=0)
        merged[place] = t
        know[homes] = merged
        if rng.random() < 0.02 and t > 5 * len(actors) and len(watched) < 400:
            watched[t] = (place, {})
        here = obs_set.intersection(homes)
        if here and watched:
            done = []
            for t0, (c, got) in watched.items():
                for o in here:
                    if o not in got and know[o, c] >= t0:
                        got[o] = t - t0
                if len(got) == len(observers):
                    done.append(t0)
            for t0 in done:
                c, got = watched.pop(t0)
                rows.append([(min(int(reach[c][x]) for x in sc.homes[o]), delay / len(actors)) for o, delay in got.items()])
    return rows


def delays(pool, level, sweeps, seeds):
    records = [r for part in pool.map(_delays, [(level, f"{level}/{s}", sweeps) for s in range(seeds)]) for r in part]
    d = np.array([x[0] for r in records for x in r], float)
    y = np.array([x[1] for r in records for x in r], float)
    slope, offset = np.polyfit(d, y, 1)
    resid = y - (slope * d + offset)
    middle = float(np.median(d))
    pairs = {"all": [], "both near": [], "both far": []}
    for r in records:
        res = [(x[0], x[1] - (slope * x[0] + offset)) for x in r]
        for i in range(len(res)):
            for j in range(i + 1, len(res)):
                pairs["all"].append((res[i][1], res[j][1]))
                if res[i][0] <= middle and res[j][0] <= middle:
                    pairs["both near"].append((res[i][1], res[j][1]))
                if res[i][0] > middle and res[j][0] > middle:
                    pairs["both far"].append((res[i][1], res[j][1]))

    def corr(values):
        if len(values) < 10:
            return None
        a = np.array(values)
        return round(float(np.corrcoef(a[:, 0], a[:, 1])[0, 1]), 4)

    def shared(values):
        """Size of the part of the residual that two observers share, in sweeps."""
        if len(values) < 10:
            return None
        a = np.array(values)
        c = float(np.mean(a[:, 0] * a[:, 1]) - a[:, 0].mean() * a[:, 1].mean())
        return round(math.copysign(math.sqrt(abs(c)), c), 4)

    return dict(
        level="calculation on the law: the lapse is counted on the run's own index of answers",
        homes=20 * 4**level, records=len(records), observers_per_record=8,
        reading="sweeps between a corner's answer and the first time a home holds it, against the contact distance",
        sweeps_per_hop=round(float(slope), 4), offset_sweeps=round(float(offset), 4),
        share_of_delay_variance_explained_by_distance=round(float(1 - resid.var() / y.var()), 4),
        residual_sd_sweeps=round(float(resid.std()), 4),
        residual_correlation_between_two_observers_of_one_record={k: corr(v) for k, v in pairs.items()},
        shared_part_of_the_residual_in_sweeps={k: shared(v) for k, v in pairs.items()},
        note="a depth would give a shared residual that shrinks with distance. A wait at the source gives the same shared residual at every distance.",
    )


# ---------------------------------------------------------------------------
def main(path, scale=1.0, workers=4):
    t0 = time.time()
    n = lambda x: max(2, int(round(x * scale)))
    out = dict(law="Double Check", seed=23122301, scale=scale)
    with ProcessPoolExecutor(workers) as pool:
        out["settlement"] = {
            "20": settlement(pool, 0, n(200), "s0"),
            "80": settlement(pool, 1, n(100), "s1"),
            "320": settlement(pool, 2, n(16), "s2"),
        }
        print("settlement", round(time.time() - t0), flush=True)
        out["settlement_stored_control"] = {
            "20": settlement(pool, 0, n(200), "t0", "stored"),
            "80": settlement(pool, 1, n(100), "t1", "stored"),
        }
        out["order_of_records"] = {
            "320": order(pool, 2, 60, n(8), (2, 4, 6), n(40)),
            "1280": order(pool, 3, 60, n(8), (4, 8, 12), n(40)),
        }
        print("order", round(time.time() - t0), flush=True)
        out["particles"] = {
            "reversed corners, 80 homes": particles(pool, 1, n(200), "p1", "corner", "kept", 2000),
            "odd homes, 80 homes": particles(pool, 1, n(200), "p2", "home", "kept", 2000),
            "reversed corners, 320 homes": particles(pool, 2, n(48), "p3", "corner", "kept", 1024),
            "odd homes, 320 homes": particles(pool, 2, n(48), "p4", "home", "kept", 1024),
            "control, unshared words": unshared(pool, n(2000), "u"),
        }
        print("particles", round(time.time() - t0), flush=True)
        out["boundary"] = {
            "80": boundary(pool, 1, n(60), "b1"),
            "320": boundary(pool, 2, n(24), "b2"),
        }
        print("boundary", round(time.time() - t0), flush=True)
        out["three_ways"] = {
            "kept answers, 80 homes": mermin(pool, 1, n(16), n(250), "m1", "kept"),
            "kept answers, 320 homes": mermin(pool, 2, n(15), n(20), "m2", "kept"),
            "stored answers (control), 80 homes": mermin(pool, 1, n(16), n(250), "m3", "stored"),
        }
        print("three ways", round(time.time() - t0), flush=True)
        out["delays"] = {
            "320": delays(pool, 2, 120, n(8)),
            "1280": delays(pool, 3, 120, n(8)),
        }
    out["seconds"] = round(time.time() - t0, 1)
    with open(path, "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
    print("done", out["seconds"], flush=True)


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 1.0, int(sys.argv[3]) if len(sys.argv) > 3 else 4)
