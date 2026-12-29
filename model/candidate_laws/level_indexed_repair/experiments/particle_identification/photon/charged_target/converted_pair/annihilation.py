"""Can every signed deposit disappear after D's first receipt, without another grant?"""

from collections import Counter
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FREE = run_path(str(HERE / "free_pair.py"))
PAIR, FLOW = FREE["PAIR"], FREE["FLOW"]
B, T, D = FREE["B"], FREE["T"], FREE["D"]
peers = FREE["peers"]


def zero_endpoints(q, hands):
    graph = FLOW["Counts"](D, q, 2, hands)
    # At the first zero reading the last recipient has nonzero coefficient.
    assert graph.cap == 12 and len(graph.sites) == 148 and len(q) == 36
    assert all(v not in q and FLOW["working"](v) for v in peers(D))
    ball = {D}
    for _ in range(6):
        assert all(FLOW["working"](v) for u in ball for v in peers(u))
        ball = FLOW["expand"](ball)
    assert any(not FLOW["working"](v) for u in ball for v in peers(u))
    parts = FREE["masks"](graph, q, hands, {T: 1, D: 2})
    candidates = []
    for endpoint in sorted(q):
        j = graph.sites.index(endpoint)
        domains = [
            (graph.final[i] if i == j else graph.normal[i])
            & parts[i][0]
            & graph.by_cap[-1][i]
            for i in range(len(graph.sites))
        ]
        if graph.prune(domains, range(len(domains))):
            candidates.append(endpoint)
            assert not graph.possible(domains, []), endpoint
    return candidates


def ticket_control(q, edge_count):
    # Opposite local differences with the single active unit at the neutral B.
    # B is already inside the observed support collar. Give the generic count
    # constructor its explicit zero coefficient as it also tests q[root].
    coeff = dict(q)
    coeff[B] = 0
    ready = {B: peers(B).index(T)}
    graph = FLOW["Counts"](B, coeff, 1, ready)
    parts = FREE["masks"](graph, coeff, ready, {B: 1, T: 2})
    counts = Counter({(B, T): edge_count})
    domains = []
    for i, u in enumerate(graph.sites):
        role = graph.final[i] if u == T else graph.normal[i]
        allowed = role & parts[i][0] & graph.by_cap[-1][i]
        for j, _ in graph.links[i]:
            v = graph.sites[j]
            allowed &= graph.slots[i, j].get((counts[u, v], counts[v, u]), 0)
        domains.append(allowed)
    return graph.possible(domains, range(len(domains)))


def positive_control(q, offsets, width):
    """Native, two distinct openings registered before opening the live source.

    The reference is quiet. Relative to it the active bank has one more stock
    at B, one less at T, and B facing T instead of its next door.
    """
    acq = run_path(str(HERE / "acquire.py"))
    lab = acq["LAB"]
    mesh, ids, _ = acq["BENCH"]["setup"](width, 1, B, B, False, False)
    h, s = mesh.hand.copy(), mesh.stock.copy()
    h[ids[B]] = peers(B).index(T)
    s[ids[B]], s[ids[T]] = 1, 0
    open_bank = lab["SP"]["Settlement"](replace(mesh, hand=h, stock=s)).advance()
    h_ref, s_ref = h.copy(), s.copy()
    h_ref[ids[B]] = (int(h[ids[B]]) + 1) % 3
    s_ref[ids[T]] = 1
    reference = lab["SP"]["Settlement"](
        replace(mesh, hand=h_ref, stock=s_ref)
    ).advance()
    assert (
        reference.settled and not lab["book"](reference) and not lab["book"](open_bank)
    )
    cut = lab["reserve"](open_bank, [ids[B]])
    lab["admit"](cut, [ids[B]], limit=0)

    def observed(bank):
        return PAIR["panel"]([acq["assay"](bank, ids, u) for u in PAIR["PROBES"]])

    def residues(state, standard):
        result = {}
        for u, (n, k) in state.items():
            m, j = standard[u]
            value = (q.get(u, 0) * (n - m) + offsets[u][k] - offsets[u][j]) % 3
            if value:
                result[u] = value
        return result

    initial, standard = observed(cut), observed(reference)
    assert initial[B] == (2, 0) and standard[B] == (1, 1)
    assert initial[T] == (0, 2) and standard[T] == (1, 2)
    assert residues(initial, standard) == {B: 1, T: 2}
    assert all((cut.stock != reference.stock).nonzero()[0] == sorted((ids[B], ids[T])))
    assert (cut.hand != reference.hand).nonzero()[0].tolist() == [ids[B]]
    cut.advance()
    assert cut.settled
    words = lab["book"](cut)
    assert words == {B: "00", T: "04"}
    assert list(bytes.fromhex(words[B]) + bytes.fromhex(words[T])) == PAIR["ticket"](
        B, T
    )
    assert observed(cut) == standard
    assert (cut.stock == reference.stock).all() and (cut.hand == reference.hand).all()
    return words


def main(with_native):
    q, offsets = FLOW["prior"]["calibrate"](
        FREE["load"](FREE["CHARGE"] / "books.json.gz")
    )
    strict, other = FREE["measured"](q)
    domain = FLOW["expand"](FLOW["expand"](FLOW["expand"](set(q))))
    assert all(strict.get(u) == other.get(u) for u in domain)
    assert zero_endpoints(q, strict) == [
        32674362,
        32676864,
        32676940,
        32676982,
        33358340,
    ]
    assert len(zero_endpoints(q, {})) == 19
    assert ticket_control(q, 1) and not ticket_control(q, 0)
    print(
        "No all-zero cut at any of 36 possible final recipients, including with all doors free."
    )
    print(
        "The count test accepts B→T on the opposite adjacent pair; deleting that ticket fails."
    )
    if with_native:
        assert positive_control(q, offsets, 3) == positive_control(q, offsets, 4)
        print(
            "Native positive control: B pays 00, T receives 04; both signed differences vanish."
        )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit(
            "Enable assertions. --native repeats the adjacent control on both collars."
        )
    main(bool(sys.argv[1:]))
