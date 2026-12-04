"""Two-path vacancy transfer with all stock and electric records kept through reunion."""
import argparse
from collections import defaultdict
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from ....electric import CHARGE_THIRDS, swap_term
from model.experiments.joined_seam.replay import KAPPA, LOADS, VACANT, WEAK_DOWN, WEAK_UP
from ...receipts import matches

HERE = Path(__file__).resolve().parent
ROWS = HERE.parents[1]
WIRING = ROWS / "row_30/collective-wiring.json"
SOURCE = ROWS / "row_26/neutral_field_source/receipt.json"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
OUT = HERE / "matter.json"


def phase(k):
    """exp(i k pi/6), reduced exactly in Q(i,sqrt(3))."""
    angle = sp.pi * (k % 12) / 6
    return sp.cos(angle) + sp.I * sp.sin(angle)


def norm(z):
    return sp.expand(z * sp.conjugate(z))


@dataclass(frozen=True)
class Circuit:
    owners: tuple
    edges: tuple
    rim: tuple
    leaf: int
    hub: int
    leaves: tuple

    def bond(self, a, b):
        return self.edges.index(tuple(sorted((a, b))))


def instrument():
    source = json.loads(SOURCE.read_bytes())
    raw = WIRING.read_bytes()
    if (sha256(raw).hexdigest() != source["wiring_sha256"] or source["manifest_sha256"] != MANIFEST):
        raise ValueError("Different electric chart or source")
    wiring = json.loads(raw)
    if wiring["manifestSHA256"] != MANIFEST or wiring["source"]["rank"] != 49:
        raise ValueError("Different birth aperture")
    edges = tuple(sorted((e["a"], e["b"]) for e in wiring["edges"]))
    if any(a >= b for a, b in edges) or len(set(edges)) != len(edges):
        raise ValueError("Expected distinct canonical seams")
    owners = tuple(sorted({a for pair in edges for a in pair}))
    hub, leaves = source["source_hub"], tuple(source["source_leaves"])
    birth = {wiring["source"]["a"], wiring["source"]["b"]}
    rim, = [f for f in wiring["faces"] if birth <= set(f) and not set(f) & {hub, *leaves}]
    mid, leaf = min((n, l) for n in rim for l in leaves if tuple(sorted((n, l))) in edges)
    i = rim.index(mid)
    step = 1 if rim[(i-1) % 6] < rim[(i+1) % 6] else -1
    # In traversal order: incoming A, contact A, exit A, exit B, transit B, incoming B.
    route = tuple(rim[(i + step * j) % 6] for j in (-1, 0, 1, 2, 3, 4))
    return Circuit(owners, edges, route, leaf, hub, leaves)


def exchanged(chart, word, a, b):
    stocks, flux = word
    i, j = chart.owners.index(a), chart.owners.index(b)
    e = chart.bond(a, b)
    direction = 1 if a < b else -1
    term = swap_term(stocks[i], stocks[j], direction * flux[e])
    new_stocks, new_flux = list(stocks), list(flux)
    new_stocks[i], new_stocks[j] = term.left, term.right
    new_flux[e] = direction * term.flux
    return tuple(new_stocks), tuple(new_flux)


def expose(chart, state, a, b, k):
    """Exponentiate the contrast and odd-exchange projectors on the joint records."""
    i, j = chart.owners.index(a), chart.owners.index(b)
    stay = (1 + phase(-k)) / 2
    move = 1 - stay
    out = defaultdict(int)
    for word, amplitude in state.items():
        stocks, _ = word
        contrast = LOADS[stocks[i]] - LOADS[stocks[j]]
        amp = amplitude * phase(-k * KAPPA * contrast**2)
        out[word] += amp * stay
        out[exchanged(chart, word, a, b)] += amp * move
    expanded = {key: sp.expand(value) for key, value in out.items()}
    return {key: value for key, value in expanded.items() if value != 0}


def gauss(chart, word):
    stocks, flux = word
    charge = dict.fromkeys(chart.owners, 0)
    for (a, b), f in zip(chart.edges, flux, strict=True):
        charge[a] += f
        charge[b] -= f
    return tuple(charge[a] - CHARGE_THIRDS[s] for a, s in zip(chart.owners, stocks, strict=True))


def prepare(chart, source):
    stocks = [WEAK_UP] * len(chart.owners)
    flux = [0] * len(chart.edges)
    if source in ("star", "star_loop", "relocated_hub"):
        stocks[chart.owners.index(chart.hub)] = WEAK_DOWN
        for colour, leaf in enumerate(chart.leaves, 1):
            stocks[chart.owners.index(leaf)] = colour
            flux[chart.bond(chart.hub, leaf)] = -1 if chart.hub < leaf else 1
    elif source != "blank":
        raise ValueError("Unknown source")
    word = tuple(stocks), tuple(flux)
    if source == "relocated_hub":
        other = min(leaf for leaf in chart.leaves if leaf != chart.leaf)
        word = exchanged(chart, word, chart.hub, other)
    elif source == "star_loop":
        # Bring the hub's charged lower stock to the ring, make a complete tour,
        # then retrace the approach. All stocks and approach fluxes are restored.
        mid = chart.rim[1]
        cycle = chart.rim[1:] + chart.rim[:1]
        tour = (chart.hub, chart.leaf, *cycle, mid, chart.leaf, chart.hub)
        for a, b in zip(tour, tour[1:]):
            word = exchanged(chart, word, a, b)
        if word[0] != tuple(stocks) or sum(v*v for v in word[1]) - sum(v*v for v in flux) != 54:
            raise ValueError("Incomplete 27-unit work tour")
    launch = list(word[0])
    launch[chart.owners.index(chart.rim[0])] = VACANT
    opening = tuple(launch), word[1]
    if any(gauss(chart, opening)):
        raise ValueError("Unbalanced opening")
    return opening


def acquire(chart, opening, k, *, quadrature=0, recombine=1, echo=False):
    """Mark a relative launch phase on the neutral number modes on a fresh copy."""
    a, mid, left, right, transit, b = chart.rim
    state = expose(chart, {opening: sp.S.One}, a, b, 3)
    if quadrature:
        bit = chart.owners.index(b)
        state = {word: amp * (sp.I**quadrature if word[0][bit] == VACANT else 1)
                 for word, amp in state.items()}
    for x, y in ((a, mid), (b, transit)):
        state = {exchanged(chart, word, x, y): amp for word, amp in state.items()}
    state = expose(chart, state, mid, chart.leaf, k)
    if echo:
        state = expose(chart, state, mid, chart.leaf, -k)
    for x, y in ((mid, left), (transit, right)):
        state = {exchanged(chart, word, x, y): amp for word, amp in state.items()}
    state = expose(chart, state, left, right, 3 * recombine)
    outcomes = defaultdict(int)
    for word, amp in state.items():
        stocks, _ = word
        if stocks.count(VACANT) != 1 or any(gauss(chart, word)):
            raise ValueError("Nonconserving joint history")
        vacancy = chart.owners[stocks.index(VACANT)]
        outcomes[vacancy, stocks[chart.owners.index(chart.leaf)]] += norm(amp)
    by_owner = [sp.expand(sum(v for (n, _), v in outcomes.items() if n == owner))
                for owner in (left, right, chart.leaf)]
    if sp.expand(sum(by_owner)) != 1:
        raise ValueError("Vacancy missing at the two exits and the side owner")
    return by_owner, outcomes


def forecast(k, same, quadrature=0, recombine=1):
    h = (1 + phase(-k)) / 2
    a = phase(-KAPPA*k) * h
    s = 1 if same else h
    overlap = sp.re(sp.expand(a * sp.conjugate(s * sp.I**quadrature)))
    base = 1 + norm(a)
    return [sp.expand((base - 2*recombine*overlap)/4),
            sp.expand((base + 2*recombine*overlap)/4), sp.expand((1-norm(a))/2)]


def report():
    chart = instrument()
    readings = []
    preparations = {}
    for source in ("blank", "star", "star_loop", "relocated_hub"):
        opening = prepare(chart, source)
        preparations[source] = {"electric_storage": str(sp.Rational(sum(f*f for f in opening[1]), 2)),
                                "opening_stocks": opening[0], "opening_flux": opening[1]}
        for k in (0, 1, -1, 3):
            banks = []
            contrasts = []
            for q in (0, 1):
                for sign in (1, -1):
                    counts, joint = acquire(chart, opening, k, quadrature=q, recombine=sign)
                    if counts != forecast(k, source == "blank", q, sign):
                        raise ValueError("Causal path forecast differs from joint evolution")
                    if sign == 1:
                        contrasts.append(counts[1] - counts[0])
                    banks.append({"launch_quadrature": q, "recombiner_sign": sign,
                                  "vacancy_probabilities": list(map(str, counts)),
                                  "vacancy_and_side_stock": [
                                      [owner, stock, str(sp.expand(prob))]
                                      for (owner, stock), prob in sorted(joint.items())]})
            # The two unnormalized exit differences are the real and imaginary
            # quadratures. Only the contacted arm can lose its vacancy to the side.
            coherence_squared = sp.simplify(sum(d*d for d in contrasts) / (1 - 2*counts[2]))
            echo, _ = acquire(chart, opening, k, echo=True)
            if echo != [0, 1, 0]:
                raise ValueError("Reversing the side booking failed to restore the bright port")
            readings.append({"source": source, "angle_pi_over_6": k, "banks": banks,
                             "exit_difference_quadratures": [str(sp.expand(d)) for d in contrasts],
                             "normalized_coherence_squared": str(coherence_squared),
                             "vacancy_probabilities_after_echo": list(map(str, echo))})
    return {"manifest_sha256": MANIFEST, "wiring_sha256": sha256(WIRING.read_bytes()).hexdigest(),
            "owners": chart.owners, "oriented_edges": chart.edges, "routed_ring": chart.rim,
            "side_owner": chart.leaf, "source_hub": chart.hub, "preparations": preparations,
            "outcome_order": ["first_exit", "second_exit", "side_escape"], "readings": readings}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        if not matches(OUT, result):
            raise SystemExit("Different material interferometer receipt")
        print("Verified both exits, the escaping vacancy, the side echo and the stored-energy shift.")
    else:
        print(json.dumps(result, indent=2))
