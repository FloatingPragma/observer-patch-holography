"""Compare complete observed notebook prefixes on grounded radius-two sets."""

import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parents[2]
ARCHIVE = EXPERIMENTS / "downstream"
FILES = {
    "opening": "22567c223eec9726be88b5da3d02f5db820c7367328ffe96061b73cd6e89f774",
    "flights": "1609f4f2b617a40fc7e3cb07013599b04a1244f624267a0f191389b032ec626b",
}
CANDIDATES = ((21, 1), (22, 33), (94, 24), (308, 20), (380, 11))


def canonical(obj):
    # This is a complete record key. Equality does not depend on a digest.
    return json.dumps(obj, sort_keys=True, separators=(",", ":"))


def local_entries(e):
    u, v = e["sender"], e["peer"]
    common = dict(
        sender=u, receiver=v, side=e["door"], ordinal=e["sent"], delivered=e["packet"]
    )
    if "direct" in e:
        common["direct"] = e["direct"]
    yield u, dict(**common, action="issue", word=e["outWord"], after=e["issue"])
    if "receipt" in e:
        yield (
            v,
            dict(
                **common,
                action="receipt",
                word=e["inWord"],
                before=e["before"],
                after=e["receipt"],
            ),
        )


def region(doors, center):
    nodes = {center}
    for _ in range(2):
        nodes |= {v for u in nodes for v in doors[u] if v < len(doors)}
    return sorted(nodes)


def equal_books(rays, cold, center, ball):
    # Each cold book includes its entire opening byte tape and absolute state.
    # All releases use the single, checked opening. Inside the region there
    # are no external grants; any subsequent local change is one of these entries.
    common = tuple(canonical(cold[str(u)]) for u in ball)
    groups = defaultdict(list)
    for donor, history in sorted(rays.items()):
        if donor in ball:
            continue
        pages = {u: [] for u in ball}
        for hop, e in enumerate(history, 1):
            for site, entry in local_entries(e):
                if site in pages:
                    pages[site].append(canonical(entry))
            if e["peer"] == center:
                key = (common, tuple(tuple(pages[u]) for u in ball))
                groups[key].append((donor, hop))
    return groups


def chosen_cut(donor, hop, rays, cold, doors, q, ball):
    n = len(doors)
    before = [cold[str(u)]["state"]["hand"] for u in range(n)]
    hands = before.copy()
    pages = [[] for _ in doors]
    offsets = [0] * n
    for e in rays[donor][:hop]:
        u, v = e["sender"], e["peer"]
        assert v < n and hands[u] == e["door"]
        hands[u] = (hands[u] + 1) % 3
        offsets[u] ^= q[u] ^ q[v]
        for u, entry in local_entries(e):
            pages[u].append(entry)
    for u, (a, b, _) in enumerate(doors):
        phases = (0, q[u] ^ q[a], q[a] ^ q[b])
        assert offsets[u] == phases[hands[u]] ^ phases[before[u]]
    assert not any(offsets[u] for u in ball)
    exterior = [u for u, bit in enumerate(offsets) if bit and u not in ball]
    last = rays[donor][hop - 1]
    assert len(exterior) % 2 ^ q[last["peer"]] == q[donor]
    return dict(
        donor=donor,
        hop=hop,
        sourceParity=q[donor],
        oddExterior=exterior,
        exteriorXor=len(exterior) % 2,
    ), pages


def outside_meter(doors, q, ball, pair):
    # This rule uses a fixed allowed endpoint for each side, independently
    # of which candidate actually supplied the unit. Never double-count a ticket.
    n = len(doors)
    excluded = set(ball) | set(pair)
    enrolled, unavailable = {}, []
    for u, adj in enumerate(doors):
        for side, v in enumerate(adj):
            if q[u] == q[v]:
                continue
            if u not in excluded:
                enrolled[u, side] = (u, "issue")
            elif v < n and v not in excluded:
                enrolled[u, side] = (v, "receipt")
            else:
                unavailable.append((u, side, v))
    return enrolled, unavailable


def reported_terms(enrolled, notebooks):
    """Count each weighted ticket once from the allowed local journals alone."""
    terms = []
    for owner in sorted(notebooks):
        for line in notebooks[owner]:
            key = line["sender"], line["side"]
            if enrolled.get(key) == (owner, line["action"]):
                s = line["after"]
                terms.append(
                    (
                        line["action"],
                        line["sender"],
                        line["receiver"],
                        line["side"],
                        line["ordinal"],
                        s["credit"],
                        s["entry"],
                    )
                )
    return terms


def third_party(chosen, rays, cold, doors, q, ball, center):
    _, a, b = chosen
    enrolled, unavailable = outside_meter(doors, q, ball, (a[0], b[0]))
    output = []
    seen_receipts = []
    for source, hop in (a, b):
        value, pages = chosen_cut(source, hop, rays, cold, doors, q, ball)
        # The scalar decoder only receives the registered non-donor, exterior
        # station books. All are prior to the matched cut along the paid causal path.
        allowed = {owner for owner, _ in enrolled.values()}
        terms = reported_terms(enrolled, {owner: pages[owner] for owner in allowed})
        if not unavailable:
            assert len(terms) % 2 == value["exteriorXor"]
            assert (len(terms) % 2) ^ q[center] == value["sourceParity"]
        output.append(
            dict(
                source=source, hop=hop, count=len(terms), contributionXor=len(terms) % 2
            )
        )
        seen_receipts.append({row for row in terms if row[0] == "receipt"})
    different = sorted(seen_receipts[0] ^ seen_receipts[1])
    witness = None
    if different:
        r = different[0]
        witness = dict(
            recordedIn=a[0] if r in seen_receipts[0] else b[0],
            payer=r[1],
            payee=r[2],
            side=r[3],
            ordinal=r[4],
            payeeCredit=r[5],
            payeeEntry=r[6],
        )
    e = rays[a[0]][a[1] - 1]
    return dict(
        donors=[a[0], b[0]],
        centerReceipt=[
            e["sender"],
            center,
            e["door"],
            e["sent"],
            e["receipt"]["credit"],
            e["receipt"]["entry"],
        ],
        issueReportedSides=sum(act == "issue" for _, act in enrolled.values()),
        receiptReportedSides=sum(act == "receipt" for _, act in enrolled.values()),
        uncoveredSides=unavailable,
        complete=not unavailable,
        arms=output,
        differingThirdPartyReceipt=witness,
    )


def compare(mask, center, rays, cold, doors, words):
    n = len(doors)
    q = [(mask & w).bit_count() % 2 for w in words] + [0]
    ball = region(doors, center)
    # Flatness is stronger than agreement of the frozen scans at endpoints.
    assert all(q[u] == q[v if v < n else n] for u in ball for v in doors[u])
    assert all(q[k] for k in (22, 28, 26, 30))
    groups = equal_books(rays, cold, center, ball)
    choices = []
    shared = set()
    mixed_classes = 0
    for (_, suffix), cut_list in groups.items():
        mixed_classes += int(len({q[s] for s, _ in cut_list}) > 1)
        for a, b in combinations(cut_list, 2):
            if q[a[0]] != q[b[0]]:
                choices.append((sum(map(len, suffix)), a, b))
                shared.add((a[0], b[0]))
    result = dict(
        mask=mask,
        center=center,
        ball=ball,
        commonInteriorStockCoefficient=q[center],
        eligibleReceipts=sum(map(len, groups.values())),
        distinctPooledBooks=len(groups),
        mixedParityPooledBooks=mixed_classes,
        oppositeParitySourcePairs=sorted(shared),
    )
    if choices:
        _, a, b = min(choices)
        witnesses = [chosen_cut(s, h, rays, cold, doors, q, ball) for s, h in (a, b)]
        (x, px), (y, py) = witnesses
        assert all(px[u] == py[u] for u in ball)
        assert x["exteriorXor"] != y["exteriorXor"]
        ticket = px[center][-1]
        match = dict(
            payee=center,
            payer=ticket["sender"],
            side=ticket["side"],
            ordinal=ticket["ordinal"],
            receiverCredit=ticket["after"]["credit"],
            receiverEntry=ticket["after"]["entry"],
            compared=[x, y],
            exteriorOffsetDisagreement=sorted(
                set(x["oddExterior"]) ^ set(y["oddExterior"])
            ),
            exteriorPaymentBookDisagreement=[
                u for u in range(n) if u not in ball and px[u] != py[u]
            ],
            interiorEntriesByObserver={u: len(px[u]) for u in ball if px[u]},
        )
        if (mask, center) == (308, 20):
            match["matchingEntries"] = {u: px[u] for u in ball if px[u]}
            assert sum(map(len, match["matchingEntries"].values())) == 5
        result["witness"] = match
        best = min(
            choices,
            key=lambda c: (
                len(outside_meter(doors, q, ball, (c[1][0], c[2][0]))[1]),
                c,
            ),
        )
        result["thirdPartyComparison"] = third_party(
            best, rays, cold, doors, q, ball, center
        )
    return result


def score():
    archives = {}
    for name, digest in FILES.items():
        raw = (ARCHIVE / (name + ".json.gz")).read_bytes()
        assert sha256(raw).hexdigest() == digest
        archives[name] = json.loads(gzip.decompress(raw))
    opening, flights = archives["opening"], archives["flights"]
    assert (
        opening["seed"] == flights["seed"] == 1597
        and opening["fingerprint"] == flights["opening"]
    )
    cold = opening["coldBooks"]
    graph = [cold[str(u)]["neighbours"] for u in range(len(cold))]
    # The archive uses its physical sink index beyond the working station count.
    doors = [[min(v, len(cold)) for v in row] for row in graph]
    rays = {int(u): route for u, route in flights["rays"].items()}
    ordinary = runpy.run_path(str(ARCHIVE / "check.py"))["ordinary"]
    for u, events in rays.items():
        ordinary(cold, u, events)
    charge = EXPERIMENTS.parent / "openwave/charge"
    cert = runpy.run_path(str(charge / "check_halves.py"))["parity_basis"](graph)
    assert cert == json.loads((charge / "certificate.json").read_text())["certificate"]
    cases = [
        compare(m, v, rays, cold, doors, cert["siteSignatures"]) for m, v in CANDIDATES
    ]
    assert [r["mixedParityPooledBooks"] for r in cases] == [3, 2, 3, 4, 0]
    return dict(seed=1597, recordedDonors=len(rays), archiveSHA256=FILES, cases=cases)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    result = score()
    text = json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n"
    path = HERE / "matches.json"
    if args.record:
        with path.open("x") as f:
            f.write(text)
    assert path.read_text() == text
    for row in result["cases"]:
        print(
            row["mask"],
            row["center"],
            row["eligibleReceipts"],
            row["distinctPooledBooks"],
            row["mixedParityPooledBooks"],
        )
