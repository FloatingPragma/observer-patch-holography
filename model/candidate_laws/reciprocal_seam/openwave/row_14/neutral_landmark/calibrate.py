"""One returned weak reference on all destinations and an exact field ledger."""

from fractions import Fraction as F

import networkx as nx
import numpy as np
import sympy as sp


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


class Reference:
    """Ground once. All right-hand sides sum to zero, eliminating this choice."""

    def __init__(self, meter, swap):
        graph = meter.graph
        self.graph = graph
        self.n = len(graph)
        self.g = meter.exact
        self.den = meter.den
        self.edges = sorted(graph.edges)
        D = np.zeros((self.n, len(self.edges)), dtype=object)
        for e, (i, j) in enumerate(self.edges):
            D[i, e], D[j, e] = 1, -1
        self.D = D
        L = D @ D.T
        det = int(sp.Matrix(L[1:, 1:].tolist()).det(method="domain-ge"))
        check(det % self.den == 0, "Tree denominator")
        self.trees = det
        self.diameter = max(
            F(self.g[i, i] + self.g[j, j] - 2*self.g[i, j], self.den)
            for i in graph for j in graph
        )
        # Independent shots on each enrolled pair with the remainder balanced
        # by three colours outside that edge. The upper has zero response.
        for a, b in self.edges:
            check(a < b and graph.has_edge(a, b), "Reciprocal endpoint")
            for k, delta in ((4, 0), (5, 3)):
                for x, y, sign in ((k, 0, 1), (0, k, -1)):
                    (column,) = swap[x][y]
                    check(column["changeThirds"] == sign*delta, "Moving weak tag")

    def calibration(self, probe):
        # Each column is the signed sum of path crossings over *all* trees.
        v = self.g[:, probe, None] - self.g
        paths = (self.D.T @ v) * (self.trees // self.den)
        delta = -np.eye(self.n, dtype=object)
        delta[probe] += 1
        check(np.array_equal(self.D @ paths, self.trees * delta), "Tree ensemble cuts")
        check(np.all(abs(paths) <= self.trees), "Path is simple")
        check(not paths[:, probe].any(), "Parked reference")
        # An independently calculated integer calibration on the opposite
        # orientation gives the same response with both signs reversed.
        unit = 3 * paths.sum(axis=1)
        check(np.array_equal(self.D @ unit, (delta * (3*self.trees)).sum(axis=1)),
              "Mean weak transfer")
        return {"sensor_order": "ascending enrolled edges",
                "signed_sum_thirds": list(map(int, unit)),
                "divisor": self.trees * self.n, "trees": self.trees}

    def compare(self, layout, neg, pos):
        core, probe = layout[:9], layout[9]
        bank = self.calibration(probe)
        mean = np.zeros(self.n, dtype=object)
        mean[core] = 1
        mean[probe] = -9  # three times the mean raw charge, including the probe
        g = self.g
        raw = F(neg["released_work"]) - F(pos["released_work"])
        grad = F(neg["minimum_gradient"]) - F(pos["minimum_gradient"])
        work = F(mean @ g @ mean, 162*self.den)
        centered_gap = grad + work

        def gap(receivers):
            n = len(receivers)
            d = np.zeros(self.n, dtype=object)
            d[list(receivers)] = -3
            d[probe] += 3*n
            v = g @ d
            change = F((2*n*mean + 3*d) @ v, 54*n*n*self.den)
            return raw - change

        whole = gap(self.graph)
        # Keep the destination while averaging trees, then square each
        # calibrated displacement separately before pooling destinations.
        per_destination = sum(gap([i]) for i in self.graph)/self.n
        trace = F(self.n*int(np.trace(g)) - int(g.sum()), self.n*self.den)
        check(whole-per_destination == trace/(2*self.n) and per_destination < 0,
              "Order of destination averaging")
        j = np.array(bank["signed_sum_thirds"], dtype=object)
        divisor = bank["divisor"]
        self_work = F(j @ j, 18*divisor**2)
        interference = F((self.D.T @ (g @ mean)) @ j, 27*self.den*divisor)
        check(raw - self_work - interference == whole, "Facing counter sum")
        # Sweep the charged probe on a common *gradient* preparation.
        corrected = set()
        core_mean = mean.copy()
        core_mean[probe] = 0
        for k in sorted(set(self.graph)-set(core)):
            q = core_mean.copy()
            q[k] = -9
            initial = centered_gap - F(q @ g @ q, 162*self.den)
            d = np.full(self.n, -3, dtype=object)
            d[k] += 3*self.n
            corrected.add(initial - F((2*self.n*q + 3*d) @ g @ d,
                                      54*self.n**2*self.den))
        check(corrected == {whole - raw + grad}, "Probe movement")
        # Test departures from equal votes. This is an upper bound on the
        # change of positive-sector mean work at fixed delivered fields.
        m = self.n * core_mean - 9*np.ones(self.n, dtype=object)
        voltage = g @ m
        excursion = F(max(voltage)-min(voltage), 9*self.n*self.den)
        tv = F(1, self.n)
        error = tv*excursion + tv**2 * self.diameter/2
        dist = nx.multi_source_dijkstra_path_length(self.graph, core, weight=None)
        remote = {}
        for d in range(1, max(dist.values()) + 1):
            outside = sorted(i for i in self.graph if dist[i] >= d)
            remote[str(d)] = {"destinations": len(outside), "gap": gap(outside)}
        check(whole - error > 0 and remote["2"]["gap"] < 0, "Reference discrimination")
        return {
            "probe": probe, "reference": bank,
            "uncorrected_neutral_minus_positive": raw,
            "reference_self": self_work, "reference_cross": interference,
            "neutral_work": F(neg["released_work"]),
            "corrected_positive_work": F(neg["released_work"]) - whole,
            "corrected_neutral_minus_positive": whole,
            "square_before_pooling_destinations": per_destination,
            "destination_variance": whole-per_destination,
            "retained_positive_static_mean": work + raw - whole,
            "gradient_gap_all_71_probes": next(iter(corrected)),
            "weight_total_variation": tv, "max_error": error,
            "lower_after_error": whole - error, "distant_destinations": remote,
        }
