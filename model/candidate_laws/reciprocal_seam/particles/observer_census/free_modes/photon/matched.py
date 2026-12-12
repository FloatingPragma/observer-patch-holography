"""A collective vacuum-return witness on the Level 202 charged circuit."""

import json
from math import sinh, sqrt, factorial
import networkx as nx
import numpy as np
from scipy.stats import beta
from direction import (
    launch_and_read,
    load_chart,
    edge,
    sides,
    swap_term,
    SOURCE,
    METER,
    prepare_arms,
    first_front,
    signed_incidence,
    field,
    launch,
    need,
    CHARGE_THIRDS,
    H,
    ACTION,
)

TIME = 49
N = 2**30
SEED = 1557806149


def routes(graph, origin, rim):
    # Each path transposition leaves the intermediate labels in place.
    stage = []
    tokens = list(origin)
    for i in range(2):
        path = nx.shortest_path(graph, tokens[i], rim[i])
        links = list(zip(path, path[1:]))
        stage += links + links[:-1][::-1]
        tokens = [
            rim[i] if x == path[0] else path[0] if x == rim[i] else x for x in tokens
        ]
    need(tokens == list(rim[:2]), "Probe placement")
    cycle = list(sides(rim)) + [(rim[i], rim[i + 1]) for i in range(4, 0, -1)]
    return stage + cycle + stage[::-1]


def panel():
    setup, _, early, _, word = launch_and_read()
    chart, edges, faces, source = load_chart()
    birth = next(g for g in chart["gateways"] if tuple(g[:2]) == SOURCE)
    arms, info = prepare_arms(edges, faces, birth, source)
    ids = sorted(first_front(faces, source))
    inc = signed_incidence(faces)
    contacts = [e for e in edges if any(i in ids for i, _ in inc.get(e, []))]
    C = np.array([[dict(inc[e]).get(i, 0) for i in ids] for e in contacts])
    graph = nx.Graph(edges)
    graph.remove_nodes_from(info["positive_route"] + list(info["compensators"]))
    meter = faces[METER]
    accessible = nx.node_connected_component(graph, meter[0])
    active = [i for i, x in enumerate(ids) if set(faces[x]) <= accessible]
    need(len(active) == 100, "Receiver support")
    stock = dict.fromkeys(graph, 4)
    stock.update(zip(meter, word))
    lengths = []
    for i in active:
        route = routes(graph, (meter[0], meter[-1]), faces[ids[i]])
        lengths.append(len(route))
        for sign in (1, -1):
            labels = stock.copy()
            flux = dict.fromkeys(edges, 0)
            for a, b in route if sign == 1 else route[::-1]:
                need(graph.has_edge(a, b), "Gateway")
                t = swap_term(labels[a], labels[b])
                labels[a], labels[b] = t.left, t.right
                flux[edge(a, b)] += t.flux * (1 if a < b else -1)
            target = {
                edge(a, b): sign * (-1 if a < b else 1) for a, b in sides(faces[ids[i]])
            }
            need(
                labels == stock and {e: v for e, v in flux.items() if v} == target,
                "Restored route",
            )
    initial = np.array([int(arms[0].read(*e)) for e in contacts])
    running = 0
    for (a, b), label in zip(sides(meter), word, strict=True):
        running += CHARGE_THIRDS[label]
        initial[contacts.index(edge(a, b))] += running * (1 if a < b else -1)
    J = 3 * C[:, ids.index(source)]
    digest, bank = launch(
        field.COLLIDER,
        contacts,
        [faces[i] for i in ids],
        initial,
        dict(blank=0 * J, send=J),
        TIME,
    )
    need(digest == setup["engine_sha256"], "Same engine")
    K = C.T @ C
    k, V = np.linalg.eigh(K)
    nu = np.sqrt(k - k * k / 36)
    U = V * ((nu - 1j * H * k / 2) / np.sqrt(2 * ACTION * nu))
    z = early * np.exp(-2j * (TIME - 13) * np.arcsin(np.sqrt(k) / 6))
    observed = bank["send"][TIME] - bank["blank"][TIME]
    need(
        np.max(
            abs(
                C @ V @ (np.sqrt(2 * ACTION / nu) * z.real)
                - (observed / 9**TIME).astype(float)
            )
        )
        < 1e-11,
        "Field",
    )
    return (
        setup,
        U[active],
        z,
        early,
        [ids[i] for i in active],
        lengths,
        K,
        active,
        ids.index(source),
    )


def lower(p, a, b):
    # Success vector has squared norms a on the target and b on its complement.
    need(0 <= p <= a + b, "Probability outside instrument")
    return max(0, sqrt(a * p) - sqrt(b * (a + b - p))) ** 2 / (a + b) ** 2


def experiment():
    setup, W, z, early, labels, lengths, K, active, j = panel()
    m = np.vdot(z, z).real
    f = z / sqrt(m)
    coeff = np.linalg.lstsq(W.T, f, rcond=None)[0]
    projected = W.T @ coeff
    a = np.vdot(projected, projected).real
    need(abs(np.vdot(projected, f) - a) < 1e-12, "Projection")
    gram = W.conj() @ W.T
    s = np.diag(gram).real
    # For odd n the detector coefficient is (4/3 - 2**n/6).
    scale = 4 / 3 * np.exp(s / 2) + np.exp(2 * s) / 6
    L = abs(coeff) @ scale
    h = W.conj() @ z
    amp = np.vdot(coeff, 4 / 3 * np.sinh(h) - np.sinh(2 * h) / 6)
    selected = abs(amp / L) ** 2 / sinh(m)
    tail = 0.0
    partial = 0j
    for n in range(1, 22, 2):
        q = 4 / 3 - 2**n / 6
        partial += q * np.vdot(coeff, h**n) / factorial(n)
        if n > 1:
            tail += q * q * np.vdot(coeff, (gram**n) @ coeff).real / factorial(n)
    exact_tail = np.vdot(
        coeff,
        (
            16 / 9 * np.sinh(gram)
            - 4 / 9 * np.sinh(2 * gram)
            + np.sinh(4 * gram) / 36
            - gram
        )
        @ coeff,
    ).real
    need(
        abs(partial - amp) < 1e-12 and abs(tail - exact_tail) < 1e-12,
        "Occupation expansion",
    )
    # Directly sum coherent-state overlaps for the two incoming arms.
    x = np.array([-1, 1, -2, 2])[:, None]
    weights = (
        np.array([4 / 3, -4 / 3, -1 / 6, 1 / 6])[:, None]
        * coeff.conj()
        * np.exp(x * x * s / 2)
        / (2 * L)
    )
    need(abs(np.sum(abs(weights)) - 1) < 1e-12, "Controller")

    def response(y):
        return np.sum(
            weights
            * np.exp(-0.5 * (x * x * s + np.vdot(y, y).real) - x * (W.conj() @ y))
        )

    def odd(y):
        return abs(response(y) - response(-y)) ** 2 / (2 * (1 - np.exp(-2 * m)))

    need(abs(odd(z) - selected) < 1e-13, "Independent arm sum")
    rates = dict(
        selected=selected,
        one=a * a / L**2,
        marked=abs(response(z)) ** 2,
        same_energy_coherent=abs(response(f * sqrt(m / np.tanh(m)))) ** 2,
        blank=abs(response(z * 0)) ** 2,
        wrong_time=odd(early),
        three=abs(np.vdot(coeff, (h / sqrt(m)) ** 3) * (4 / 3 - 8 / 6)) ** 2
        / (6 * L**2),
    )
    rng = np.random.default_rng(SEED)
    records = {}
    eps = 0.01 / (2 * len(rates))
    for name, p in rates.items():
        clicks = int(rng.binomial(N, p))
        lo = beta.ppf(eps, clicks, N - clicks + 1) if clicks else 0
        hi = beta.ppf(1 - eps, clicks + 1, N - clicks)
        records[name] = dict(probability=p, coincidences=clicks, interval=[lo, hi])
    lo = records["selected"]["interval"][0]
    need(
        lo
        > max(records[k]["interval"][1] for k in rates if k not in ("selected", "one")),
        "Controls",
    )
    return dict(
        calibration=setup,
        comparison=TIME,
        seed=SEED,
        per_setting=N,
        records=records,
        match=a,
        early_match=np.linalg.norm(
            np.linalg.lstsq(W.T, early / sqrt(m), rcond=None)[0] @ W
        )
        ** 2,
        normalizer=L,
        odd_tail=tail,
        any_one_lower=lower(lo * L**2, a, tail),
        target_one_lower=lower(lo * L**2, a * a, a - a * a + tail),
        longest_route=max(lengths),
        faces=labels,
        coefficients=[[v.real, v.imag] for v in coeff],
    )


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2, default=float))
