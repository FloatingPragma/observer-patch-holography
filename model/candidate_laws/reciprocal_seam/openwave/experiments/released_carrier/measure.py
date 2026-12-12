"""Receiver comparison on enrolled Level 1 contacts. Run with Python 3.12."""
from collections import Counter, deque
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SEAM = HERE.parents[2]
RER = SEAM.parents[2]
sys.path.insert(0, str(RER))
from model.candidate_laws.reciprocal_seam.electric import (  # noqa: E402
    CHARGE_THIRDS as Q, repair_terms, swap_term,
)

ARCHIVE = SEAM / 'runs/level1-seed2026120113.npz'
DIGEST = '7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e'
MANIFEST = 'af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3'
LOAD = (0, 1, 1, 1, 1, 1, 2)
# Ordered paths have plus then minus, from A, B and the common compensator C.
MESSAGES = {'idle': (), 'A+': (0, 5), 'A-': (1, 4), 'B+': (2, 5), 'B-': (3, 4)}


def replay(home, schedule):
    """The local records omit declined contacts. Index 1 is the first enrolled one."""
    load = list(home)
    books = [[] for _ in home]
    strict = []
    for _, i, j in schedule:
        x, y = load[i], load[j]
        birth = abs(x - y) == 2
        if birth:
            load[i] = load[j] = 1
            strict.append((i, j))
        books[i].append((j, x, y, int(birth), load[i]))
        books[j].append((i, y, x, int(birth), load[j]))
    return load, books, strict


def archive():
    assert sha256(ARCHIVE.read_bytes()).hexdigest() == DIGEST
    with np.load(ARCHIVE) as f:
        assert int(f['level']) == 1 and int(f['seed']) == 2026120113
        rows, peers, rev = (f[k].tolist() for k in ('primary_rows', 'neighbors', 'reverse'))
    adj = [{} for _ in rows]
    for i, row in enumerate(rows):
        for k, j in enumerate(peers[i]):
            t = rev[i][k]
            assert peers[j][t] == i and rev[j][t] == k
            depth = row[8+2*k] + 256*row[9+2*k]
            assert depth == rows[j][8+2*t] + 256*rows[j][9+2*t]
            assert bool(depth) == bool((row[7] >> k) & (rows[j][7] >> t) & 1)
            if depth:
                adj[i][j] = depth
            else:
                assert row[4+k] >> 4 == 3
        assert len(set(adj[i].values())) == len(adj[i])
    schedule = sorted((k, i, j) for i, nb in enumerate(adj) for j, k in nb.items() if i < j)
    assert len(rows) == 80 and len(schedule) == 105
    final, books, _ = replay([row[0] for row in rows], schedule)
    for i, book in enumerate(books):
        assert final[i] == rows[i][1]
        for j, x, y, birth, _ in book:
            assert rows[i][4+peers[i].index(j)] == x + 4*y + 16*birth
    return adj, schedule


def distances(adj, i):
    d = {i: 0}
    todo = deque([i])
    while todo:
        v = todo.popleft()
        for w in adj[v]:
            if w not in d:
                d[w] = d[v] + 1
                todo.append(w)
    return d


def writing(n, paths, active, fake=False, neutral=()):
    code = [4] * n
    if fake or not active:
        code[paths[4][0]] = 5
    for h, (s, a, b) in enumerate(paths):
        code[a], code[b] = (0, 6) if h % 2 == 0 else (6, 0)
        if h in active:
            if fake:
                code[a] = 4 if h % 2 == 0 else 5
            else:
                code[s] = code[b]
    # The six prepared doubles and one lower single are balanced by 21 spectators.
    spectators = sorted(set(range(n)) - {x for path in paths for x in path} - set(neutral))
    for i in spectators[:21]:
        code[i] = 1
    return code


def verify_arms(adj, schedule, paths):
    for active in MESSAGES.values():
        code = writing(len(adj), paths, active)
        final, books, strict = replay([LOAD[x] for x in code], schedule)
        expected = []
        for h, (s, a, b) in enumerate(paths):
            edge = (s, a) if h in active else (a, b)
            expected.append(tuple(sorted(edge)))
            event = next(p for p in books[b] if p[0] == a)
            if event[2] != (1 if h in active else LOAD[code[a]]) or final[b] != event[-1]:
                return False
        if sorted(strict) != sorted(expected):
            return False
    return True


def search(adj, schedule):
    """Exhaust candidates up to and including the first feasible support diameter."""
    d = [distances(adj, s) for s in range(len(adj))]
    options = {}
    for s, nb in enumerate(adj):
        arms = [(s, a, b) for a in nb for b, k in adj[a].items()
                if k > nb[a] and d[s][b] >= 2]
        forks = [p for p in combinations(arms, 2) if len(set(p[0] + p[1])) == 5]
        if forks:
            options[s] = forks
    candidates = sorted((max(d[i].get(j, 999) for i, j in combinations(sites, 2)), sites)
                        for sites in combinations(options, 3))
    best = None
    stats = Counter()
    for diameter, sites in candidates:
        if diameter >= 999 or (best is not None and diameter > best[0]):
            break
        stats['examined triples'] += 1
        for forks in product(*(options[s] for s in sites)):
            arms = sum(forks, ())
            support = {i for path in arms for i in path}
            if len(support) != 15 or any(d[s][b] < 2 for s in sites for _, _, b in arms):
                continue
            confirmations = sum(any(k > adj[b][a] and j not in support for j, k in adj[b].items())
                                for _, a, b in arms)
            for flips in product((0, 1), repeat=3):
                paths = sum((pair[::-1] if flag else pair for pair, flag in zip(forks, flips)), ())
                key = (diameter, -confirmations, paths)
                if best is not None and best <= key:
                    continue
                if verify_arms(adj, schedule, paths):
                    best = key
    if best is None:
        raise ValueError('no three-fork support')
    return best, dict(stats)


def guarded_search(adj, schedule):
    d = [distances(adj, s) for s in range(len(adj))]
    forks = {}
    for s, nb in enumerate(adj):
        arms = [(s, a, b, z) for a in sorted(nb, key=nb.get)[:2]
                for b, k in adj[a].items() if k > nb[a] and b not in nb
                for z, t in adj[a].items() if t < nb[a] and z not in nb]
        if len(arms) == 2:
            forks[s] = tuple(arms)
    candidates = []
    for sites in combinations(forks, 3):
        arms = sum((forks[s] for s in sites), ())
        support = {i for p in arms for i in p}
        if len(support) != 21 or any(d[s][i] < 2 for s in sites for p in arms for i in p[2:]):
            continue
        diameter = max(d[i][j] for i, j in combinations(sites, 2))
        confirmations = sum(any(k > adj[b][a] and j not in support for j, k in adj[b].items())
                            for _, a, b, z in arms)
        for flips in product((0, 1), repeat=3):
            guarded = sum((forks[s][::-1] if flag else forks[s] for s, flag in zip(sites, flips)), ())
            paths = tuple(arm[:3] for arm in guarded)
            if verify_arms(adj, schedule, paths):
                candidates.append((diameter, -confirmations, guarded))
    return min(candidates), len(candidates)



def kernel():
    """Local certificate. The collar of a strict event is retained by the work seam."""
    columns = {}
    for x, y in product(range(7), repeat=2):
        terms = repair_terms(x, y)
        assert sum(t.amplitude**2 for t in terms) == 1
        assert len(terms) == (4 if abs(LOAD[x] - LOAD[y]) == 2 else 1)
        for t in terms:
            assert t.flux == Q[t.left] - Q[x] == Q[y] - Q[t.right]
            if t.collar is None:
                assert (x, y, t.amplitude) == (t.left, t.right, 1)
            else:
                assert sorted((t.left, t.right)) == [4, 5]
                sign = t.collar[1]
                assert sign == LOAD[x] - LOAD[y]
                assert (x, y) == ((0, 6) if sign < 0 else (6, 0))
        for op, values in enumerate((terms, (swap_term(x, y),))):
            columns[f'{op}{x}{y}'] = sorted([t.left, t.right, int(2*t.amplitude),
                                             *(t.collar or (-1, 0)), t.flux] for t in values)
    return columns


def colour(schedule, native):
    """Pass one of three equal-charge sharp colours and reconstruct the reference overlap."""
    outcomes = []
    for c in (1, 2, 3):
        stocks = [4] * 80
        stocks[9] = c
        flux, route = [], [9]
        for _, i, j in schedule:
            x, y = stocks[i], stocks[j]
            t = repair_terms(x, y)[0] if native else swap_term(x, y)
            assert t.amplitude == 1 and t.collar is None
            stocks[i], stocks[j] = t.left, t.right
            if stocks.index(c) != route[-1]:
                route.append(stocks.index(c))
            flux.append(t.flux)
        outcomes.append((stocks[20], (stocks[:20] + stocks[21:], flux)))
    # Complete the receiver decoder by assigning the out-of-colour outcome to red.
    # Each retained hidden overlap contributes 1/9 to the input-reference Bell test.
    def decode(c):
        return c if c in (1, 2, 3) else 1

    overlap = sum(decode(ci) == i and decode(cj) == j and hi == hj
                  for i, (ci, hi) in enumerate(outcomes, 1)
                  for j, (cj, hj) in enumerate(outcomes, 1))
    if native:
        assert all(c == 4 for c, _ in outcomes) and len({tuple(h[0]) for _, h in outcomes}) == 3
    return {'route': route, 'stocks_at_20': [v[0] for v in outcomes], 'Bell_ninths': overlap}


def local_forks():
    """All assignments at one fork, even when z or b entered from arbitrary earlier services."""
    out = {}
    for order in ((0, 1), (1, 0)):
        contacts = [(1, 5), (2, 6)] + [(0, 1+j) for j in order] + [(1, 3), (2, 4)]
        schedule = [(k, i, j) for k, (i, j) in enumerate(contacts)]

        def read(data, extra=None):
            events = schedule if extra is None else schedule[:4] + [(4, 1+extra, 7)] + schedule[4:]
            _, b, _ = replay(data, events)
            return tuple(b[i][0][1:] for i in (5, 6, 3, 4))

        fixed = (0, 2, 2, 0, 1, 1)
        valid = {read((v,) + fixed): v for v in range(3)}
        assert len(valid) == 3
        found = Counter()
        nopeer = Counter()
        for values in product(range(3), repeat=7):
            rows = read(values)
            if rows in valid:
                assert values[0] == valid[rows]
                found[values[0]] += 1
            for signature, v in valid.items():
                if all(a[:1]+a[2:] == b[:1]+b[2:] for a, b in zip(rows, signature)):
                    nopeer[f'{v} read from {values[0]}'] += 1
        for k, x in enumerate((2, 0)):
            assert valid[read((1,) + fixed + (x,), extra=k)] == x
        out[str(order[0])] = {'assignments': 3**7, 'accepted_per_source': dict(found),
                              'without_peer': dict(nopeer), 'extra_contact_forgeries': 2}
    return out


def terminal_record(books, paths):
    return tuple(tuple(books[b]) for _, _, b in paths)


def exterior_controls(adj, schedule, paths):
    """Every load-changing sharp rewriting of an exterior pair at fixed total load and charge."""
    idle = writing(len(adj), paths, ())
    keys = {terminal_record(replay([LOAD[c] for c in writing(len(adj), paths, active)], schedule)[1],
                            paths): msg for msg, active in MESSAGES.items()}
    exterior = set(range(len(adj))) - {s for s, _, _ in paths}
    changes = Counter()
    for i, j in combinations(sorted(exterior), 2):
        one_link = j in adj[i]
        choices = {(LOAD[x], LOAD[y]) for x, y in product(range(7), repeat=2)
                   if LOAD[x] != LOAD[idle[i]] and LOAD[x] + LOAD[y] == LOAD[idle[i]] + LOAD[idle[j]]
                   and Q[x] + Q[y] == Q[idle[i]] + Q[idle[j]]}
        for u, v in choices:
            home = [LOAD[x] for x in idle]
            home[i], home[j] = u, v
            label = keys.get(terminal_record(replay(home, schedule)[1], paths), 'rejected')
            changes[('enrolled ' if one_link else 'other ') + label] += 1
    return dict(changes)


def experiment(adj, schedule, guarded=False):
    if guarded:
        (diameter, confirmations, full), n = guarded_search(adj, schedule)
        paths, witnesses = tuple(p[:3] for p in full), [p[3] for p in full]
        search_info = {'eligible_orientations': n}
    else:
        (diameter, confirmations, paths), search_info = search(adj, schedule)
        witnesses = []
    sites = [paths[i][0] for i in (0, 2, 4)]
    tips = [b for _, _, b in paths]
    d = [distances(adj, s) for s in sites]
    assert all(min(ds[b] for ds in d) >= 2 for b in tips+witnesses)
    if guarded:
        for s, a, b, z in full:
            assert sorted(adj[a], key=adj[a].get) == [z, s, b]
            assert a in sorted(adj[s], key=adj[s].get)[:2]
    support = set(sites + tips + witnesses + [a for _, a, _ in paths])
    later = {b: [j for j in adj[b] if j not in support and adj[b][j] > adj[b][a]]
             for _, a, b in paths}
    assert sum(map(bool, later.values())) == -confirmations

    def records(code):
        home = [LOAD[x] for x in code]
        final, books, strict = replay(home, schedule)
        assert not replay(final, schedule)[2]
        pre = [next(row for row in books[z] if row[0] == a)
               for z, (_, a, _) in zip(witnesses, paths)]
        return terminal_record(books, paths), pre, final, strict

    signatures, masks, examples, cut_masks = {}, {}, {}, {}
    for word in product(range(3), repeat=3):
        active = tuple(2*k + int(v == 0) for k, v in enumerate(word) if v != 1)
        code = writing(len(adj), paths, active, neutral=witnesses)
        if sum(word) == 3:
            assert sum(Q[x] for x in code) == 0 and sum(LOAD[x] for x in code) == 80
        books, pre, final, strict = records(code)
        flags = tuple(next(row for row in book if row[0] == a)[3] == 0
                      for book, (_, a, _) in zip(books, paths))
        assert tuple(i for i, f in enumerate(flags) if f) == active
        assert all(all(row[-1] == final[b] and not row[3] for row in book if row[0] in later[b])
                   for book, b in zip(books, tips))
        assert tuple(1 + int(flags[2*i]) - int(flags[2*i+1]) for i in range(3)) == word
        assert all(x == 1 and y == (h % 2)*2 and st == 0 for h, (_, x, y, st, _) in enumerate(pre))
        cut = tuple((i, j) for i, j in strict if (i in sites) != (j in sites))
        assert cut not in cut_masks
        cut_masks[cut] = word
        label = ''.join(map(str, word))
        signatures[word] = (books, pre)
        masks[label] = ''.join(str(int(f)) for f in flags)
        if sum(word) == 3:
            counterfeit, prior, _, _ = records(writing(len(adj), paths, active, True, witnesses))
            examples[label] = {'terminal_books': books, 'witness_rows': pre,
                               'terminal_match_fake': counterfeit == books,
                               'witness_match_fake': prior == pre,
                               'strict': strict, 'final_terminal_loads': [final[x] for x in tips]}
    assert len(cut_masks) == len(set(masks.values())) == 27
    idle = writing(len(adj), paths, (), neutral=witnesses)
    for stocks in product(range(7), repeat=3):
        code = idle.copy()
        for s, c in zip(sites, stocks):
            code[s] = c
        assert records(code)[:2] == signatures[tuple(LOAD[c] for c in stocks)]
    balanced = {masks[k] for k in examples}
    corruptions = [s[:i]+str(1-int(s[i]))+s[i+1:] for s in balanced for i in range(6)]
    assert not balanced.intersection(corruptions)
    return {'paths_source_middle_terminal': paths, 'witnesses': witnesses, 'diameter': diameter,
            'search': search_info, 'later_spectators': later, 'idle_stock_codes': idle,
            'balanced_examples': examples, 'rejected_single_bit_flips': len(corruptions),
            'all_masks': masks, 'distinct_crossing_matchings': len(cut_masks),
            'all_stock_words_tested': 7**3, 'strict_on_repeated_sweep': 0,
            'exterior_pair_alternatives': None if guarded else exterior_controls(adj, schedule, paths)}


def measure():
    adj, schedule = archive()
    return {'release': '20261203-electric-seams-v1', 'level': 1, 'seed': 2026120113,
            'manifest_sha256': MANIFEST, 'archive_sha256': DIGEST, 'services': len(schedule),
            'kernel_columns_sha256': sha256(json.dumps(kernel(), sort_keys=True).encode()).hexdigest(),
            'terminals': experiment(adj, schedule), 'with_witnesses': experiment(adj, schedule, True),
            'local_forks': local_forks(),
            'colour': {'native': colour(schedule, True), 'exchange': colour(schedule, False)}}


if __name__ == '__main__':
    raw = json.dumps(measure(), indent=2, sort_keys=True) + '\n'
    receipt = HERE / 'readings.json'
    if sys.argv[1:] == ['--write']:
        receipt.write_text(raw)
    elif sys.argv[1:]:
        raise SystemExit('Use --write for a new receipt, or no options to check it.')
    else:
        assert raw == receipt.read_text()
        print('All readings reproduced.')
