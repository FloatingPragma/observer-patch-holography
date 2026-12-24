"""Recover reports with the three equalities shared by both response laws."""

from itertools import combinations
import numpy as np


class Tied(ValueError):
    """The supplied comparisons have not determined the next delivery."""


def consensus(rows):
    for a, b in combinations([r for r in rows if r is not None], 2):
        if np.array_equal(a, b):
            return a
    return None


class Links:
    def __init__(self, screen, first):
        # The supplied chart names receivers and corners. No settlement used.
        self.peer = screen.across
        for h, row in enumerate(self.peer):
            if len(set(self.peer[row].flat) - {h}) != 6:
                raise ValueError("The six comparisons need distinct receivers")
        self.slot = (
            screen.back[:, None, :] + 1 + np.arange(3) - np.arange(3)[:, None]
        ) % 3
        self.back = screen.back
        self.sign = self.orientation(screen, first)
        raw = abs(self.gather(first))
        launch = []
        for words in raw:
            q = consensus(words.T)
            if q is None or min(q) <= 0:
                raise Tied("No repeated launch")
            launch.append(q)
        self.launch = np.array(launch, dtype=object)
        self.first = self.receive(np.repeat(self.launch[:, :, None], 3, axis=2))

    def gather(self, x):
        """Exchange receiver and sender indices. Involutive in the supplied chart."""
        return x[self.peer[:, None, :], self.slot, self.back[:, None, :]]

    def orientation(self, screen, first):
        # Directed side h,k carries the opposite of the first sign received there.
        local = -np.sign(first[:, 0, :]).astype(int)
        remote = -local[self.peer, self.back]
        signs = local.copy()
        for h, k in zip(*np.where(local != remote), strict=True):
            # One endpoint is at fault. Read the other sides of the corner
            # from outside BOTH suspect endpoints.
            j = self.peer[h, k]
            vote = 1
            for i, l in zip(*np.where(screen.homes == screen.homes[h, k]), strict=True):
                if i != h:
                    vote *= remote[i, l] if i in (h, j) else local[i, l]
            signs[h, k] = vote
        if not signs.all() or np.any(signs != -signs[self.peer, self.back]):
            raise Tied("Incompatible signs")
        check = np.ones(screen.n_corners, dtype=int)
        np.multiply.at(check, screen.homes, signs)
        if np.any(check != 1):
            raise Tied("Unsettled report")
        return signs

    def receive(self, y):
        return self.gather(self.sign[:, None, :] * y)

    def align(self, x):
        return self.sign[:, None, :] * self.gather(x)

    def ordered(self, raw):
        """One bad receiver per group, in common units."""
        result = [self.first]
        for group in raw[1:]:
            guesses = self.align(group) + result[-1]
            z = [consensus(row.T) for row in guesses]
            if any(row is None for row in z):
                raise Tied("No repeated reply")
            result.append(self.receive(np.stack(z)[:, :, None] - result[-1]))
        return np.stack(result)


def scales(a, b, d):
    """Necessary positive scales u for u*a - v*b = d. None means unrestricted."""
    if any(b):
        i = next(i for i, t in enumerate(b) if t)
        a, d = ([t[j] * b[i] - t[i] * b[j] for j in range(3)] for t in (a, d))
    for p, q in zip(a, d, strict=True):
        if p:
            k = q / p
            return (
                {k}
                if k > 0 and all(k * r == s for r, s in zip(a, d, strict=True))
                else set()
            )
    return set() if any(d) else None


def peer_options(a, others, d):
    options = set()
    for b in others:
        values = scales(a, b, d)
        if values is None:
            return None
        options.update(values)
    return options


def resolve(options):
    """At least five of the six comparisons are honest for any honest home."""
    if len(options) != 6:
        raise ValueError("Expected six distinct peers")
    wild = options.count(None)
    if wild >= 5:
        return None
    votes = [o for o in options if o is not None]
    return {k for k in set().union(*votes) if wild + sum(k in o for o in votes) >= 5}


def indirect(links, previous, aligned, receiver):
    """What nine-word report could this receiver have received next?"""
    answer = None
    for row in aligned:
        options = []
        for i, h in enumerate(links.peer[receiver]):
            j = links.back[receiver, i]
            for k in range(3):
                if j != k:
                    options.append(
                        peer_options(
                            row[h, :, j],
                            aligned[:, h, :, k],
                            previous[h, :, k] - previous[h, :, j],
                        )
                    )
        gains = resolve(options)
        if gains is None:
            return None
        for g in gains:
            # One triple from each of three senders, registered at the sender.
            data = g * row[links.peer[receiver], :, links.back[receiver]]
            if answer is not None and not np.array_equal(answer, data):
                return None
            answer = data
    return answer


def anchored(links, previous, aligned, receiver, z):
    """An agreed reply fixes one lane and hence tests a whole candidate record."""
    answer = None
    senders = links.peer[receiver]
    back = links.back[receiver]
    known = [
        (i, z[h] - previous[h, :, back[i]])
        for i, h in enumerate(senders)
        if z[h] is not None
    ]
    if not any(any(expected) for _, expected in known):
        return None
    for row in aligned:
        block = row[senders, :, back]
        g = next(
            (
                x / y
                for i, expected in known
                for x, y in zip(expected, block[i], strict=True)
                if y
            ),
            None,
        )
        if (
            g is None
            or g <= 0
            or any(not np.array_equal(g * block[i], v) for i, v in known)
        ):
            continue
        if answer is not None and not np.array_equal(answer, g * block):
            return None
        answer = g * block
    return answer


def next_group(links, previous, aligned):
    """Allow one unknown faulty book. Never accept a single unsupported claim."""
    n = len(previous)
    votes = [indirect(links, previous, aligned, h) for h in range(n)]
    missing = sum(a is None for a in votes)
    rounds = 0
    while True:
        z = []
        for h in range(n):
            estimates = [
                previous[h, :, k] + votes[j][links.back[h, k]]
                for k, j in enumerate(links.peer[h])
                if votes[j] is not None
            ]
            z.append(consensus(estimates))
        if all(a is not None for a in z):
            return links.receive(np.stack(z)[:, :, None] - previous), (missing, rounds)
        progress = False
        for j in range(n):
            if votes[j] is None:
                votes[j] = anchored(links, previous, aligned, j, z)
                progress |= votes[j] is not None
        if not progress:
            raise Tied(f"{sum(a is None for a in z)} senders unresolved")
        rounds += 1


def decode(screen, raw):
    links = Links(screen, raw[0])
    aligned = np.stack([links.align(row) for row in raw[1:]])
    rows = [links.first]
    trace = []
    for _ in range(len(aligned)):
        words, stats = next_group(links, rows[-1], aligned)
        rows.append(words)
        trace.append(list(stats))
    return np.stack(rows), trace
