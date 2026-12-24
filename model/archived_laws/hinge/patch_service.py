"""Marked 20→80 service with independent books and paired physical posts."""

from . import memory, native_patch as native
from .seam_refinement import ask, segment
from .signed_service import Book, HUBS, PATCH


class PatchService:
    """Commands, seam choices, reliable routing and the tape are supplied."""

    def __init__(self, levels, requests, seed):
        self.levels = tuple(level[0] for level in levels)
        self.fine = levels[-1]
        self.requests = tuple(requests)
        self.books = {4*h + i: Book(seed) for h in HUBS for i in range(4)}
        self.retained = {u: [] for u in self.books}
        self.external = [[] for _ in range(80)]
        self.internal = [[] for _ in range(80)]

    def exchange(self, u, v, code):
        """The driving end need not be the asking end."""
        f, g = native.frames(self.fine, u, v)
        meter = native.actuator
        x = meter.send(*code, f, meter.motor.P - meter.motor.phi)
        y = x[[f.index(k) for k in g] + [12]]
        a = meter.decode(meter.meter(x), f)
        b = meter.decode(meter.meter(y), g)
        if a != b or a != code:
            raise ValueError("Pulse disagreement")
        return a, b

    def receive(self, u, n, code):
        book = self.books[u]
        if book.done != n:
            raise ValueError("Missing or duplicate occurrence")
        port, w = code
        book.record(self.requests[n], port % 4, w)
        self.retained[u].append((n, port % 4, w))

    def forward(self, u, v):
        n, p, w = self.retained[u][-1]
        a, b = self.exchange(u, v, (p + 4, w))
        self.internal[u].append((n, u, v, *a))
        self.internal[v].append((n, u, v, *b))
        self.receive(v, n, b)

    def spread(self, u):
        centre = 4 * (u // 4) + 3
        self.forward(u, centre)
        for v in range(centre - 3, centre):
            if v != u:
                self.forward(centre, v)

    def post(self, u, v, authors, code):
        a, b = self.exchange(u, v, code)
        self.external[u].append((v, (*authors, *a)))
        self.external[v].append((u, (*authors, *b)))
        return b

    def step(self, n, bit):
        cmd = self.requests[n]
        i, j = cmd.sender, cmd.other
        a, _, b, _ = segment(self.levels, i, j, [bit])
        u, v = sorted((a, b))
        book = self.books[u]
        if book.done != n:
            raise ValueError("Stale source")
        if cmd.reset:
            book.state = memory.blank(len(PATCH))
        w, book.state = ask(self.levels, book.state, cmd, [bit], book.coin)
        book.done += 1
        p = "XYZ*".index(cmd.axis)
        self.retained[u].append((n, p, w))
        received = self.post(u, v, (i, j), (p, w))
        self.spread(u)
        if v // 4 in HUBS:
            self.receive(v, n, received)
            self.spread(v)
            return
        # A helper post reaches the second hub via a different child.
        h = u // 4
        s, _, t, _ = segment(self.levels, h, 1 - h, [bit])
        m, port, sign = self.retained[s][-1]
        if m != n:
            raise ValueError("Stale bridge copy")
        copy = self.post(s, t, (h, 1 - h), (port + 4, sign))
        self.receive(t, m, copy)
        self.spread(t)

    def journal(self, h, bits):
        """Pool only h's four child books in the supplied route order."""
        consumed = {4*h + i: 0 for i in range(4)}
        for cmd, bit in zip(self.requests, bits, strict=True):
            i, j = cmd.sender, cmd.other
            routes = [(i, j, 0)]
            if max(i, j) > 1:
                hub = min(i, j)
                routes.append((hub, 1-hub, 4))
            for i, j, delta in routes:
                if h not in (i, j):
                    continue
                u, _, v, _ = segment(self.levels, i, j, [bit])
                if j == h:
                    u, v = v, u
                if consumed[u] == len(self.external[u]):
                    raise ValueError("Missing page")
                peer, page = self.external[u][consumed[u]]
                if peer != v or page[:3] != (i, j, "XYZ*".index(cmd.axis) + delta):
                    raise ValueError("Unexpected seam or mark")
                consumed[u] += 1
                yield page
        if any(n != len(self.external[u]) for u, n in consumed.items()):
            raise ValueError("Spurious page")
