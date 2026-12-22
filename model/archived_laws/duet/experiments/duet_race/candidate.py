"""Use the posted work when offering a payment and the local store when receiving."""

from ..duet_split.candidate import Split, duet

NAME = "duet_race"


class Race(Split):
    def __init__(self, loads, mesh, divergence, cycles, *, pay=True):
        super().__init__(loads, mesh, divergence, cycles, pay=pay)
        self.quote = None
        self._reference = None

    def publish(self, posted):
        """One incident bill and the three previous reports, as in Duet Contrast."""
        if len(posted) != len(self.mesh.pair):
            raise ValueError("one signed report per contact required")
        adj = [[] for _ in self.load]
        bills = [0] * len(adj)
        for (i, j), e in zip(self.mesh.pair, posted, strict=True):
            adj[i].append(int(j))
            adj[j].append(int(i))
            bills[i] += e**2
            bills[j] += e**2
        depth = int(duet.sphere._flood(adj)["latest_seal_version"])
        m = [0.0] * len(adj)
        bank = [1 << i for i in range(len(adj))]
        for _ in range(depth):
            m = [(bills[i] + sum(m[j] for j in row)) / 4 for i, row in enumerate(adj)]
            bank = [bank[i] | bank[a] | bank[b] | bank[c] for i, (a, b, c) in enumerate(adj)]
        assert all(mask == (1 << len(adj)) - 1 for mask in bank)
        self.quote = tuple(m)

    def readiness_prices(self, home, store_levels):
        if self.quote is None or home == self._reference:
            return store_levels, {}
        m = self.quote[home]
        return [(n + m, g) for n, g in store_levels], dict(posted=m)

    def compare(self, event, rng=None, recorded_choices=None, analyser_override=None):
        if event.kind == "reserve":
            self._reference = self.actors(event)[1 - event.choice]
        try:
            return super().compare(event, rng, recorded_choices, analyser_override)
        finally:
            self._reference = None

    def service(self, edge, rng):
        """Redraw the donor after a wait. No distant clock or acceptance probability."""
        if self.quote is None:
            raise ValueError("publish first")
        while True:
            op = duet.Opportunity("reserve", edge, int(rng.integers(2)))
            record, readings = self.compare(op, rng)
            yield record, readings
            if record["outcome"] != "waiting":
                return
