"""Does a private phase at 10 reach a distant seam within its next record?"""

from fractions import Fraction as Q
import json
from math import factorial

import networkx as nx
import numpy as np

from ....reciprocal_seam.engine import native_inputs, observer_journal
from ...source import RUNS, check_chart
from ...research.free_records.box import cli
from ..local_energy import common, invariant

SENDER = 10


def dependencies(c, info):
    runs = json.loads((RUNS / "manifest.json").read_bytes())
    run = next(r for r in runs["runs"] if r["archive_sha256"] == info["archive_sha256"])
    with np.load(RUNS / run["archive"], allow_pickle=False) as data:
        ports, loads = native_inputs(
            data["neighbors"], data["reverse"], data["primary_rows"]
        )
    owners = nx.Graph((i, j) for i, p in enumerate(ports) for _, j in p)
    assert set(c.seams) == {tuple(sorted(e)) for e in owners.edges}
    journals = {i: observer_journal(ports, loads, i) for i in owners}

    def path(owner):
        result = [owner]
        while owner != SENDER:
            (step,) = [
                (row["version"], d)
                for row in journals[owner]["versions"]
                for d in row["deliveries"]
                if [SENDER, loads[SENDER]] in d["readings"]
            ]
            v, d = step
            assert d["supplier_version"] == v - 1 and v == nx.shortest_path_length(
                owners, SENDER, owner
            )
            owner = d["supplier"]
            result.append(owner)
        return result[::-1]

    # Face and edge numbers occupy different vertex sets.
    incidence = nx.Graph((c.seams[j], i) for i, f in enumerate(c.curl) for j in f)
    send = [tuple(sorted(e)) for e in owners.edges(SENDER)]
    result = []
    for j, r in enumerate(common.READERS):
        paths = [path(owner) for owner in r]
        assert [len(p) - 1 for p in paths] == [[3, 4], [4, 4]][j]
        shortest = [nx.shortest_path(incidence, e, r) for e in common.TIPS]
        assert [len(p) // 2 for p in shortest] == ([2, 3] if j == 0 else [3, 2])
        assert min(nx.shortest_path_length(incidence, e, r) for e in send) == 4
        assert all(
            nx.shortest_path_length(incidence, e, tuple(sorted(b))) >= 4
            for e in send
            for b in owners.edges(r)
        )
        result.append(
            dict(
                receiver=list(r),
                version_routes=paths,
                face_paths=[
                    [list(item) if isinstance(item, tuple) else item for item in row]
                    for row in shortest
                ],
            )
        )
    return result


def mass(t):
    # Integral from 0 to t of c2(1-x) = x(1-x)(2-x)(3-x)/24.
    return (3 * t**2 - 11 * t**3 / 3 + 3 * t**4 / 2 - t**5 / 5) / 24


def current(a, b):
    """Lower bound on plus-minus reference current over [a,b], less errors."""
    low, high = Q(785, 1000), Q(786, 1000)
    ref = (
        sum(
            k
            * (
                (low if n % 2 == 0 else -high)
                * (k * (a * low if n % 2 == 0 else b * high)) ** (2 * n)
            )
            / factorial(2 * n)
            for k in (1, 2, 3)
            for n in range(4)
        )
        / 3
    )
    return ref - 2 * high * (Q(8, 25) * b**2 + Q(9, 16) * b)


def margin(rows, steps=128):
    # Reuse only integer-coefficient field powers and exact tail bounds.
    rates = []
    for j, row in enumerate(rows):
        for i, arm in enumerate(row["kernels"]):
            z = list(map(Q, arm["powers"]))
            assert z[0] == 0 and len(z) == 12
            tail = Q(1, 4) ** 11 * Q(4, 3)
            lo = -z[1] - sum(max(x, Q()) / 4**k for k, x in enumerate(z[2:], 1)) - tail
            hi = -z[1] - sum(min(x, Q()) / 4**k for k, x in enumerate(z[2:], 1)) + tail
            if j == i:
                assert z[1] == -Q(2, 135)
                assert Q(148, 10000) < lo <= hi < Q(215, 10000)
            else:
                assert max(abs(lo), abs(hi)) < Q(8, 10000)
            rates.append(
                dict(
                    source=arm["source"],
                    receiver=row["receiver"],
                    lower=str(lo),
                    upper=str(hi),
                    booked_three_then_free=[str(-3 * z[0]), str(3 * (z[1] - 3 * z[0]))],
                )
            )
    signal = Q()
    for i in range(steps):
        a, b = Q(i, steps), Q(i + 1, steps)
        # Both possible signs need bounds in opposite directions.
        h = current(a, b)
        signal += (
            3
            * (mass(b) - mass(a))
            * (min(148 * h, 215 * h) - 8 * 2 * Q(786, 1000))
            / 10000
        )
    assert signal > Q(29, 100000)
    return dict(
        kernel_bounds=rates, intervals=steps, bound=str(signal), lower=float(signal)
    )


def read(mounted=False):
    info = check_chart(mounted)
    previous = common.read()
    assert previous["manifest"] == info["manifest_sha256"]
    return dict(
        level1=info,
        phase_owner=SENDER,
        recipients=dependencies(invariant.chart(), info),
        difference=margin(previous["readings"]),
    )


if __name__ == "__main__":
    cli(read, __file__)
