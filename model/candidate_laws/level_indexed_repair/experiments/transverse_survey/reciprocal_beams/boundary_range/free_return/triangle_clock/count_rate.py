"""Certify source-specific receipt rates and their discrepancy on settled and active flights."""

from argparse import ArgumentParser
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_triangle import FREE, HOMES, Reader, load, site_books  # noqa: E402

SCALE = 1 << 40


def rounded_rates(sites, homes_to_measure=HOMES, donors=(47,), level="202"):
    """Verify the proposed inverse columns using only integer arithmetic."""
    homes = sorted(sites)
    n = len(homes)
    index = {h: i for i, h in enumerate(homes)}
    near = [tuple(index.get(v, n) for v in sites[h]["near"]) for h in homes]
    assert all(len(row) == 3 for row in near)
    assert all(
        near[v].count(i) == near[i].count(v)
        for i, row in enumerate(near)
        for v in set(row)
        if v < n
    )
    border = {i for i, adj in enumerate(near) if n in adj}
    stack = list(border)
    seen = set(border)
    while stack:
        for v in near[stack.pop()]:
            if v < n and v not in seen:
                seen.add(v)
                stack.append(v)
    assert len(seen) == n
    stored = load(HERE / "potentials.json.gz")[str(level)]
    rows = {}
    for home in homes_to_measure:
        w = stored[str(home)] + [0]
        assert len(w) == n + 1 and all(type(v) is int for v in w)
        j = index[home]
        residual = max(
            abs(3 * w[i] - sum(w[v] for v in adj) - adj.count(j) * SCALE)
            for i, adj in enumerate(near)
        )
        eps = residual * n * n
        rotor_margin = (
            sum(
                max(abs((v == j) * SCALE + w[v] - w[i]) for v in adj)
                for i, adj in enumerate(near)
            )
            + 2 * n * eps
        )
        pending_margin = max(map(abs, w)) + eps
        rows[home] = dict(
            mid=w[index[donors[0]]],
            perDonor={s: w[index[s]] for s in donors},
            error=eps,
            residual=residual,
            whenClear=rotor_margin,
            whenActive=rotor_margin + pending_margin,
        )
    return rows


def run():
    raw = load(FREE / "books.json.gz") | load(FREE / "held-books.json.gz")
    first_sites = site_books(1501, 0)
    graph = {h: tuple(v["near"]) for h, v in first_sites.items()}
    rates = rounded_rates(first_sites)
    spans = {}
    last_example = {}
    for key, arm in sorted(raw.items()):
        seed, mask = map(int, key.split("/"))
        sites = site_books(seed, mask)
        assert {h: tuple(v["near"]) for h, v in sites.items()} == graph
        owner = Reader(sites)
        initial = {j: sites[j]["credit"] for j in HOMES}
        ranges = {j: [0, 0] for j in HOMES}
        for n, flight in enumerate(arm["flights"], 1):
            before = {j: owner.sites[j]["credit"] - initial[j] for j in HOMES}
            path, legs = owner.read(flight, 47)
            assert path[-1] not in sites
            for j in HOMES:
                rate = rates[j]
                at_end = owner.sites[j]["credit"] - initial[j]
                lower = before[j] * SCALE - n * rate["mid"]
                upper = at_end * SCALE - n * rate["mid"]
                assert abs(upper) + n * rate["error"] <= rate["whenClear"]
                assert (
                    max(abs(lower), abs(upper)) + n * rate["error"]
                    <= rate["whenActive"]
                )
                ranges[j] = [min(lower, ranges[j][0]), max(upper, ranges[j][1])]
        spans[key] = ranges
        if mask == 0:
            last_example[key] = {
                j: owner.sites[j]["credit"] - initial[j] for j in HOMES
            }
    training = spans["1501/0"]
    held = {}
    for j in HOMES:
        windows = [
            values[j] for key, values in spans.items() if key.startswith("1503/")
        ]
        held[j] = dict(
            training=training[j],
            range=[min(x for x, y in windows), max(y for x, y in windows)],
            included=sum(
                training[j][0] <= x and y <= training[j][1] for x, y in windows
            ),
        )
    return dict(
        scale=SCALE,
        workingHomes=len(graph),
        rates=rates,
        held=held,
        after64=last_example,
        preparations=len(spans),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    value = run()
    out = HERE / "rate-readings.json"
    if args.record:
        out.write_text(json.dumps(value, indent=2) + "\n")
    assert json.loads(out.read_text()) == json.loads(json.dumps(value))
    print(
        "Harmonic residuals, finite credit bounds and held clock comparisons verified."
    )
