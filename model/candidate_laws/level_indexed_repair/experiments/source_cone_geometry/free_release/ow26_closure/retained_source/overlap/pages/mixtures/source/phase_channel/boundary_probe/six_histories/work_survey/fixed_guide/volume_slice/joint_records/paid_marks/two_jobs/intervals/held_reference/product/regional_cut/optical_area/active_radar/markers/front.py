"""What the four observers can predict from their untouched paid order."""

from graphlib import TopologicalSorter


class Front:
    """Directed ticket order, plus the four named observers' local receipt counts."""

    def __init__(self, book, chart, vertices, edges):
        local, heard = edges(book, chart)
        self.vertices = vertices
        self.local = local
        self.heard = heard
        self.receipts = {
            h: [(h, i) for i, row in enumerate(local[h]) if row[0]] for h in vertices
        }
        parents = {}
        for h, entries in local.items():
            for i in range(len(entries)):
                parents[h, i] = [(h, i - 1)] if i else []
        for h, entries in local.items():
            for i, (incoming, peer, _, ticket) in enumerate(entries):
                if not incoming and peer is not None:
                    parents[peer, heard[ticket][0]].append((h, i))
        order = list(TopologicalSorter(parents).static_order())
        self.known = {}
        for h in vertices:
            progress = {}
            for n in order:
                value = max((progress[k] for k in parents[n]), default=0)
                if n[0] == h:
                    value = local[h][n[1]][2]
                progress[n] = value
            self.known[h] = progress

    def first_reading(self, caller, mirror, gate):
        # Positive request information begins after the caller's specified receipt.
        rank = self.known[caller]
        return next((n for n in self.receipts[mirror] if rank[n] >= gate), None)

    def first_issue(self, h, gate):
        return next(
            (
                (h, i)
                for i, (incoming, _, credit, _) in enumerate(self.local[h])
                if not incoming and credit >= gate
            ),
            None,
        )

    def trial(self, i, j, gate, dwell):
        a, m = self.vertices[i], self.vertices[j]
        sent = self.first_issue(a, gate)
        at = self.first_reading(a, m, gate)
        if at is None:
            return sent, None, None, None
        mirror_mark = self.local[m][at[1]][2] + dwell
        reply = self.first_issue(m, mirror_mark)
        heard = self.first_reading(m, a, mirror_mark)
        return sent, at, reply, heard

    def summarize(self, i, j, gate, dwell):
        events = self.trial(i, j, gate, dwell)
        if any(n is None for n in events):
            return None
        s, b, e, r = [self.local[h][k] for h, k in events]
        return r[2] - s[2], r[1], b[1]
