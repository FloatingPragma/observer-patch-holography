"""Predeclared replication from the first L3 Compass archive, no new draws of the law."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from .. import certify, dimension, find, order
from ... import law
from ...compass import archive
from ...ranging import packet

HERE = Path(__file__).parent
KEY = "L3-1573001"
PLAN = "039c1ffa254d556708c20c4b0d9ab80ec096d0a771148693dbffab427e2e2a7f"
LABELS = (20, 15, 30, 22, 36, 40, 25, 53, 12, 17, 10, 14)
DRAWS, LIMIT = 30_000, 2_000_000
check = certify.check


def pins():
    check(archive.digest(HERE / "PLAN.md") == PLAN, "different prior plan")
    return dict(
        plan=PLAN,
        key=KEY,
        manifest=archive.digest(archive.ROOT / "manifest.json"),
        packet=archive.digest(packet.VIEW / (KEY + ".npz")),
    )


def receive(root):
    """Only the two sealed copies supply the signs. Reuse published contacts."""
    meta = pins()
    case = archive.cases()[KEY]
    dest = root / KEY
    check(archive.digest(root / "manifest.json") == meta["manifest"], "wrong series")
    check(
        all(archive.digest(dest / k) == v for k, v in case["files"].items()),
        "file hash",
    )
    log = json.loads((dest / "home.json").read_bytes())
    check(
        log["passes"] == case["writes"] and log["strict_repairs"] == case["strict"],
        "different run",
    )
    with np.load(dest / "pass.npz") as f, np.load(dest / "versions.npz") as g:
        tape, versions = dict(f), dict(g)
    law.audit(log, tape, versions)
    words, labels, *_ = packet.read(KEY)
    copies = []
    for h, ref in zip((0, 1279), case["seals"], strict=True):
        info, meters, hand, seal = law.deliver(log, tape, versions, h)
        check("seed" not in info and seal == ref and seal["receiver"] == h, "seal")
        np.testing.assert_array_equal(meters["lab"], labels)
        got = packet.sphere._codes(info).reshape(1280, -1, 3).transpose(1, 0, 2)
        np.testing.assert_array_equal(got, words, strict=True)
        np.testing.assert_array_equal(law.trigger(got), hand != 0)
        copies.append(hand)
        del info, meters
    np.testing.assert_array_equal(*copies, strict=True)
    check(len({s["active_sha256"] for s in case["seals"]}) == 1, "active hash")
    signs = copies[0].astype("i1")
    check(np.isin(signs, [-1, 0, 1]).all(), "sign")
    return dict(
        **meta,
        seals=case["seals"],
        sha256=sha256(signs.tobytes()).hexdigest(),
        negative=np.packbits(signs[signs != 0] < 0).tobytes().hex(),
    )


def unpack():
    row = json.loads((HERE / "receivers.json").read_bytes())
    check(all(row[k] == v for k, v in pins().items()), "different inputs")
    check(row["seals"] == archive.cases()[KEY]["seals"], "different seals")
    head, _ = archive.inputs(KEY)
    words, labels, *_ = packet.read(KEY)
    mask = law.trigger(words)
    packed = np.frombuffer(bytes.fromhex(row["negative"]), dtype="u1")
    sign = np.zeros(mask.shape, dtype="i1")
    sign[mask] = np.where(np.unpackbits(packed)[: mask.sum()], -1, 1)
    check(sha256(sign.tobytes()).hexdigest() == row["sha256"], "different signs")
    return head, labels, words, sign


def lexical(mask, degree=5, limit=LIMIT):
    lookup, full = find.signatures(mask)
    count = 0

    def visit(chosen, first, rows):
        nonlocal count
        if len(chosen) == degree:
            return count, np.array(chosen), rows
        for i in range(first, len(mask) - (degree - len(chosen)) + 1):
            if count == limit:
                break
            count += 1
            groups = find.split(rows, lookup[i])
            if groups:
                hit = visit(chosen + [i], i + 1, groups)
                if hit:
                    return hit

    hit = visit([], 0, [full])
    return count, hit


def verify(chart, reverse, signs, profile, hit, degree):
    _, chosen, sets = hit
    t, sites, queries, _ = profile
    events = [(t, int(sites[i])) for i in chosen]
    events.extend(tuple(map(int, queries[(g & -g).bit_length() - 1])) for g in sets)
    check(len(set(events)) == degree + 2**degree, "repeated event")
    readings = [[q, h, int(signs[q - 1, h])] for q, h in events]
    check(all(s in (-1, 1) for _, _, s in readings), "missing hand")
    rel = dimension.causal(events, chart)
    dimension.validate(rel, degree)
    graph = certify.successors(reverse, events)
    future = [certify.future(graph, e, events) for e in events]
    check(future == [np.flatnonzero(row).tolist() for row in rel], "order mismatch")
    out = dict(
        events=readings,
        future=future,
        source_label=t,
        degree=degree,
        query_counts=[g.bit_count() for g in sets],
        directed=int(rel.sum()),
        incomparable=len(events) * (len(events) - 1) // 2 - int(rel.sum()),
    )
    if degree == 5:
        cert = dimension.embed(rel, events, trials=20)
        out["chart"] = cert
        if cert:
            coords = cert["tx_yz"]
            out["integer_check"] = certify.verify_pairs(events, coords, graph)
            out["determinant"] = certify.anchors(coords)
            check(out["determinant"] != 0, "affine dependence")
    return out


def search():
    head, labels, words, signs = unpack()
    reverse = certify.mates(labels, words, signs)
    chart = order.earliest(head, labels)
    present = signs != 0

    def candidates(t):
        return (t, *find.profiles(chart, present, t))

    attempts = []

    def draw(profile, degree, seed):
        t, sites, events, mask = profile
        hit = find.find(mask, degree, seed, DRAWS) if len(sites) >= degree else None
        attempts.append(
            dict(
                label=t,
                degree=degree,
                sources=len(sites),
                queries=len(events),
                seed=seed,
                draws=hit[0] if hit else DRAWS if len(sites) >= degree else 0,
                success=bool(hit),
            )
        )
        return hit

    for t in LABELS:
        profile = candidates(t)
        hit = draw(profile, 5, 166000 + t)
        if hit:
            break
    if not hit:
        profile = candidates(20)
        count, hit = lexical(profile[-1])
        attempts.append(dict(label=20, degree=5, prefixes=count, success=bool(hit)))
    out = dict(
        key=KEY,
        plan=PLAN,
        receivers=archive.digest(HERE / "receivers.json"),
        active=len(words),
        contacts=int(words.size // 2),
        hands=int(present.sum()),
        attempts=attempts,
        five=None,
    )
    if hit:
        out["five"] = verify(chart, reverse, signs, profile, hit, 5)
        extra = draw(profile, 6, 167000 + profile[0])
        out["six"] = verify(chart, reverse, signs, profile, extra, 6) if extra else None
    return out


if __name__ == "__main__":
    data = receive(Path(sys.argv[1])) if len(sys.argv) > 1 else search()
    print(json.dumps(data, indent=1, allow_nan=False))
