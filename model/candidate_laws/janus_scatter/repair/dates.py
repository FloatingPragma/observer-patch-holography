"""An exchange date from fresh directional comparisons and delivered openings."""

from math import fsum, log1p, prod

from .. import reader


def openings(book, n):
    pages = {}
    for _, _, added in book:
        for home, word in added:
            if home in pages:
                raise ValueError("Repeated opening")
            pages[home] = reader.labels(word)
    if set(pages) != set(range(n)):
        raise ValueError("Incomplete set of openings")
    return tuple(pages[h] for h in range(n))


def forecast(first, edges, end, fixed=False):
    """One sign product per home for each possible date. No later signs."""
    predictions = []
    signs = first
    for _ in range(2, end+1):
        inputs = reader.cross(signs, edges)
        predictions.append(tuple(map(prod, inputs)))
        signs = [reader.permute(row, fixed) for row in inputs]
    return predictions


def strip(near, h, entry):
    word, heard, _ = entry
    arrivals = tuple(reader.turn.inputs(near, h, heard))
    fresh = tuple(reader.turn.signed(word[1+2*((i-word[0]) % 3)]) for i in range(3))
    return arrivals, fresh


def scores(pages, candidates):
    """pages[h] contains only three incoming and three fresh directions."""
    contrasts = [(h, reader.turn.evidence(*pair)) for h, pair in pages.items()]
    return [fsum(log1p(-0.5*row[h]*x) for h, x in contrasts) for row in candidates]


def unique(values):
    top = max(values)
    hits = [i for i, v in enumerate(values) if top-v < 1e-10]
    return hits[0] if len(hits) == 1 else None


class Dates:
    """Hold only one release until its cyclic wrong-source control is available."""

    def __init__(self, near, end, groups):
        self.end = end
        self.edges = reader.wiring(near)
        self.near = near
        self.groups = groups
        self.pending = self.first = None
        self.total = [[[0.0]*end for _ in range(end-1)] for _ in groups]
        # Per date, A correct/tie, B correct/tie, pooled correct/tie, both correct.
        self.counts = [[[0]*7 for _ in range(end-1)] for _ in range(2)]

    def compare(self, samples, candidates, fixed=None):
        crossed = fixed is None
        for i, pair in enumerate(samples):
            totals = []
            for side, pages in enumerate(pair):
                row = scores(pages, candidates)
                totals.append(row)
                if not crossed:
                    target = self.total[side][i]
                    for j, score in enumerate(row):
                        target[j] += score
                    target[-1] += scores(pages, [fixed[i]])[0]
            pooled = [a+b for a, b in zip(*totals, strict=True)]
            hits = [unique(row) for row in (*totals, pooled)]
            counts = self.counts[crossed][i]
            for j, hit in enumerate(hits):
                counts[2*j] += int(hit == i)
                counts[2*j+1] += int(hit is None)
            counts[-1] += int(hits[0] == hits[1] == i)

    def add(self, books):
        one, two = (openings(books[g[0]], len(books)) for g in self.groups)
        if one != two:
            raise ValueError("Groups disagree on the initial signs")
        candidates = forecast(one, self.edges, self.end)
        fixed = forecast(one, self.edges, self.end, fixed=True)
        if self.pending is None:
            self.first = candidates
        else:
            self.compare(self.pending, candidates)
        samples = [[{h: strip(self.near, h, books[h][r]) for h in g} for g in self.groups]
                   for r in range(2, self.end+1)]
        self.compare(samples, candidates, fixed)
        self.pending = samples

    def finish(self):
        self.compare(self.pending, self.first)
        return dict(counts=self.counts, scores=self.total)


def leads(report):
    for group in report["scores"]:
        for i, row in enumerate(group):
            for j, x in enumerate(row):
                if j != i and (i != 0 or j != len(row)-1):
                    yield row[i]-x
            yield row[i]  # The fair route has zero log score in this convention.
