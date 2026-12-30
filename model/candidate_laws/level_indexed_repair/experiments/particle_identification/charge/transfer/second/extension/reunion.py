"""Can one more recipient hold the whole signed change after W?

This is a necessary-condition test. Failure of every count assignment excludes
a flight. A consistent count assignment alone would not demonstrate a flight.
"""

from collections import Counter, defaultdict, deque
from functools import cache, lru_cache
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(str(HERE / "check.py"))
book, contacts, working = (prior[k] for k in ("book", "contacts", "working"))


def expand(sites):
    return sites | {v for u in sites for v in contacts(u) if working(v)}


def limit(w, units=1):
    # Up to 'units' imbalance across a contact, one more in a turn.
    # The last door on a path to collection has zero traffic.
    region = {w}
    distance = 1
    while all(working(v) for u in region for v in contacts(u)):
        larger = expand(region)
        assert larger != region
        distance += 1
        region = larger
    return (units + 1) * (distance - 1)


def rows(initial, target, sign, weight, neighbours, cap, first, regional, units=1):
    """All local triples of (sent, received), in physical door order."""
    for count in range(initial, 3 * cap + 1):
        for start in range(3 if count % 3 else 1):
            if count % 3 and first is not None and start != first:
                continue
            sent = tuple((count + 2 - (k - start) % 3) // 3 for k in range(3))
            if any(a and x is None for x, a in zip(neighbours, sent)):
                continue
            receipts = count + target - initial
            delta = weight * receipts - sum((x or 0) * a for x, a in zip(neighbours, sent))
            exact = (sign * initial + delta - sign * target) % 3 == 0
            if not (exact or regional):
                continue
            # Each walk in the stack decomposition contributes at most one.
            ranges = [
                range(max(0, a - units), min(cap, a + units) + 1) if x is not None else (0,)
                for x, a in zip(neighbours, sent)
            ]
            for got in product(*ranges):
                if sum(got) == receipts:
                    yield tuple(zip(sent, got)), exact


@cache
def table(initial, sign, weight, neighbours, cap, first, regional, units=1):
    """Encode local options as bits, grouped by role, limit and contact."""
    args = sign, weight, neighbours, cap, first, regional, units
    plain = list(rows(initial, 0, *args))
    opts = plain + list(rows(initial, units, *args))
    ordinary = (1 << len(plain)) - 1
    terminal = ((1 << len(opts)) - 1) ^ ordinary
    exact = 0
    limits = [0] * (cap + 1)
    buckets = [defaultdict(int) for _ in range(3)]
    for bit, (row, matches) in enumerate(opts):
        if matches:
            exact |= 1 << bit
        high = max(max(pair) for pair in row)
        # A partial final excursion also counts. The real T to W control
        # has two departures at T, unlike a putative continuation from W.
        n = max(a for a, _ in row) if initial else high
        if high <= n:
            limits[n] |= 1 << bit
        for k, pair in enumerate(row):
            buckets[k][pair] |= 1 << bit
    for n in range(1, cap + 1):
        limits[n] |= limits[n - 1]
    return ordinary, terminal, exact, limits, buckets


def matching(pairs):
    """Project a set of surviving rows onto its neighbour's rows."""
    @lru_cache(maxsize=512)
    def compatible(live):
        result = 0
        for here, there in pairs:
            if live & here:
                result |= there
        return result

    return compatible


class Counts:
    def __init__(self, w, q, sign, ready=None, *, units=1):
        # 'sign' is per initial unit. See free_response/composite for the
        # proof when two tasks must arrive together from a single source.
        assert units == 1 or (units == 2 and sign == q[w])
        self.targets = expand(set(q))
        self.sites = sorted(expand(expand(self.targets)))
        self.root = self.sites.index(w)
        self.normal, self.final, self.exact = [], [], []
        self.cap = limit(w, units) + int(sign != q[w])
        self.by_cap = [[] for _ in range(self.cap + 1)]
        index = {u: i for i, u in enumerate(self.sites)}
        slots = {}
        # The single-register test frees every door. Only the regional
        # test uses the directions fixed by the paid prefix through W.
        for i, u in enumerate(self.sites):
            near = tuple(q.get(v, 0) if working(v) else None for v in contacts(u))
            first = None if ready is None else ready.get(u)
            plain, target, exact, limits, buckets = table(
                units * (u == w), sign, q.get(u, 0), near, self.cap,
                first, ready is not None, units
            )
            self.normal.append(plain)
            self.final.append(target)
            self.exact.append(exact)
            for n, mask in enumerate(limits):
                self.by_cap[n].append(mask)
            for k, v in enumerate(contacts(u)):
                if v in index:
                    slots[i, index[v]] = buckets[k]
        self.slots = slots
        self.links = [[] for _ in self.sites]
        for (i, j), local in slots.items():
            remote = slots[j, i]
            pairs = [(mask, remote[b, a]) for (a, b), mask in local.items()
                     if (b, a) in remote]
            self.links[i].append((j, matching(pairs)))

    def prune(self, domains, changes):
        pending = deque(changes)
        while pending:
            i = pending.popleft()
            if not domains[i]:
                return False
            if i == self.root:
                cap = next(n for n, masks in enumerate(self.by_cap)
                           if not domains[i] & ~masks[i])
                for j, mask in enumerate(self.by_cap[cap]):
                    if domains[j] & ~mask:
                        domains[j] &= mask
                        pending.append(j)
            for j, allow in self.links[i]:
                kept = domains[j] & allow(domains[i])
                if not kept:
                    return False
                if kept != domains[j]:
                    domains[j] = kept
                    pending.append(j)
        return True

    def possible(self, domains, changes):
        """Keep both ends of each contact consistent, then split ties."""
        if not self.prune(domains, changes):
            return False
        # If all internal sites are fixed, each leaf can independently
        # select any surviving row consistent with its single neighbour.
        choices = [(d.bit_count(), i) for i, d in enumerate(domains)
                   if len(self.links[i]) > 1 and d.bit_count() > 1]
        if not choices:
            return True
        _, i = min(choices)
        options = domains[i]
        while options:
            child = domains.copy()
            child[i] = options & -options
            options -= child[i]
            if self.possible(child, [i]):
                return True
        return False

    def domains(self, target, region=()):
        # The front is at target. Within a proposed region the sign can be
        # distributed arbitrarily. W must remain outside that region.
        assert self.sites[self.root] not in region
        i = self.sites.index(target)
        domains = self.normal.copy()
        domains[i] = self.final[i]
        for j, u in enumerate(self.sites):
            if u not in region:
                domains[j] &= self.exact[j]
            domains[j] &= self.by_cap[-1][j]
        return domains

    def check(self):
        for target in sorted(self.targets):
            assert not self.possible(self.domains(target), range(len(self.sites))), target

    def centres(self, radius):
        candidates = set(self.targets)
        excluded = {self.sites[self.root]}
        for _ in range(radius):
            candidates = expand(candidates)
            excluded = expand(excluded)
        centres = []
        for y in sorted(candidates - excluded):
            region = {y}
            for _ in range(radius):
                region = expand(region)
            if self.possible(self.domains(y, region), range(len(self.sites))):
                centres.append(y)
        return len(candidates - excluded), centres

    def accepts(self, target, tickets, region=()):
        """Pin the measured counts on every contact for the positive control."""
        domains = self.domains(target, region)
        for i, u in enumerate(self.sites):
            for j, _ in self.links[i]:
                v = self.sites[j]
                count = tickets[u, v], tickets[v, u]
                domains[i] &= self.slots[i, j].get(count, 0)
        return self.possible(domains, range(len(self.sites)))


def main():
    q, _ = prior["calibrate"](book(prior["CHARGE"] / "books.json.gz"))
    archive = book(HERE.parent / "books.json.gz")
    assert len(q) == 36 and {u % 2 for u in q} == {0} and set(q.values()) == {1, 2}
    assert len(archive["guides"]) == 6
    score = runpy.run_path(str(HERE.parent / "score.py"))
    assert q == score["Q"]
    predicted = []
    for i, guide in enumerate(archive["guides"]):
        t, w = guide[2], guide[4]
        assert q[t] + q[w] == 3
        control = Counts(t, q, q[w])
        captures = []
        for p, roster in enumerate(archive["rosters"]):
            case = archive["cases"][f"{i}/{p}/full"]
            captures.append(prior["read_prefix"](case, roster, guide, q))
            cuts, events, _ = score["read"](case, roster, guide, "full")
            assert cuts[-10] == ({t: q[w]}, {t: 1})
            assert cuts[-2] == ({w: q[w]}, {w: 1})
            assert events[-10][1::2] == (t, 2) and events[-2][1::2] == (w, 1)
            tickets = Counter((u, v) for u, v, _, _ in events[-9:-1])
            assert sum(tickets.values()) == 8
            assert all(u in control.sites and v in contacts(u) for u, v in tickets)
            assert control.accepts(w, tickets)
            tickets[t, guide[3]] -= 1
            assert not control.accepts(w, tickets)
        assert len(captures) == 2 and captures[0] == captures[1]
        _, ready = captures[0]
        panel = Counts(w, q, q[w], ready)
        assert panel.centres(1) == (114, [])
        size, survivors = panel.centres(2)
        assert size == 138 and len(survivors) == 1
        predicted.append(survivors[0])
        print(f"Guide {i} after W {w}. Sole two-contact centre {survivors[0]}", flush=True)
    print("All 12 measured T to W transfers accepted. Omitting T's first issue fails.")
    counts = Counter()
    for w in sorted(q):
        test = Counts(w, q, q[w])
        assert (len(test.targets), len(test.sites)) == (85, 148)
        test.check()
        counts[test.cap] += 1
    print("36 origins x 85 recipients excluded. Origins by directed bound", sorted(counts.items()))
    # Only now open the new records. The count calculation used the old books.
    runpy.run_path(str(HERE / "read_region.py"))["verify"](predicted)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
