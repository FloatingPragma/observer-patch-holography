"""Compare neutral residents' full native observations along aligned unique flights."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from native_readings import N, SEED, cold_bank, grant, reserve


def read_view(e, u):
    if e["sender"] == u:
        return [
            "issued",
            e["peer"],
            e["door"],
            e["sent"],
            e["outWord"],
            e["packet"],
            e["issue"]["credit"],
            e["issue"]["entry"],
            e.get("direct"),
        ]
    assert e["peer"] == u
    return [
        "received",
        e["sender"],
        e["door"],
        e["sent"],
        e["inWord"],
        e["packet"],
        e["receipt"]["credit"],
        e["receipt"]["entry"],
        e["receipt"]["content"],
        e.get("direct"),
    ]


def window(b, a, r, left, right):
    assert left[0]["sender"] == b and left[0]["peer"] == a and right[0]["sender"] == a
    neutral = sorted(set(range(N)) - {a, b})
    logs = {u: [[], []] for u in neutral}
    clean = True
    onward = []
    first_cut = None
    differences = []
    hops = 0
    for i, (l, h) in enumerate(zip(left[1:], right), 1):
        assert (l["sender"], l["door"], l["sent"], l["peer"]) == (
            h["sender"],
            h["door"],
            h["sent"],
            h["peer"],
        )
        u, v = l["sender"], l["peer"]
        assert l["outWord"] == h["outWord"]
        if v < N:
            assert l["inWord"] == h["inWord"]
        hops += 1
        for j in (u, v):
            if j not in logs:
                continue
            old, new = read_view(l, j), read_view(h, j)
            logs[j][0].append(old)
            logs[j][1].append(new)
            if old != new:
                differences.append(
                    dict(step=i, home=j, kind=old[0], left=old, right=new)
                )
        if i == 1:
            assert v == r
            first_cut = l["packet"] != h["packet"]
        if (
            clean
            and i > 1
            and v not in (a, b, r)
            and v < N
            and first_cut
            and l["packet"] != h["packet"]
        ):
            onward.append(
                dict(
                    step=i,
                    home=v,
                    sender=u,
                    door=l["door"],
                    ordinal=l["sent"],
                    clock=l["receipt"]["credit"],
                    left=l["packet"][1],
                    right=h["packet"][1],
                    leftHeld=l["receipt"]["content"][1],
                    rightHeld=h["receipt"]["content"][1],
                )
            )
        if v == a:
            clean = False
        if v == b or v >= N:
            break
    assert v == b or v >= N
    seen = [j for j in neutral if logs[j][0]]
    incongruent = [j for j in seen if logs[j][0] != logs[j][1]]
    changed_retained = sorted(
        {
            d["home"]
            for d in differences
            if d["kind"] == "received" and d["left"][8] != d["right"][8]
        }
    )
    return dict(
        b=b,
        a=a,
        r=r,
        enrolled=neutral,
        visited=seen,
        steps=hops,
        ends=v,
        unequalBooks=incongruent,
        unequalRetained=changed_retained,
        unequalAtFirst=first_cut,
        onward=onward,
        firstDifference=differences[:1],
        anyNewDetector=any(j != r for j in incongruent),
        lateDifferenceWithIdenticalFirst=(not first_cut and bool(differences)),
        orderedNeutralBooks={str(j): logs[j] for j in seen},
    )


def main():
    cold_archive = json.loads(gzip.decompress((HERE / "opening.json.gz").read_bytes()))
    extra = json.loads(gzip.decompress((HERE / "stamp-controls.json.gz").read_bytes()))
    opening, cold = cold_bank()
    assert cold.fingerprint() == cold_archive["fingerprint"]
    # Enroll from the original cold books before using any downstream flight.
    old = cold_archive["coldBooks"]
    triples = []
    for b in range(N):
        a = old[str(b)]["nextRecipient"]
        if a >= N:
            continue
        r = old[str(a)]["nextRecipient"]
        if r < N and len({a, b, r}) == 3:
            triples.append((b, a, r))
    assert triples == [
        (row["upstream"], row["source"], row["gate"]) for row in extra["trials"]
    ]
    assert all(
        row["opposite"] == (old[str(b)]["parity"] != old[str(a)]["parity"])
        for (b, a, r), row in zip(triples, extra["trials"], strict=True)
    )
    rays = {}
    rows = []
    for held in extra["trials"]:
        b, a, r = held["upstream"], held["source"], held["gate"]
        for u in (b, a):
            if u not in rays:
                z = reserve(cold, [u])
                rays[u] = grant(z, u)
        result = window(b, a, r, rays[b], rays[a])
        assert result["unequalAtFirst"] == held["changed"]
        rows.append(dict(opposite=held["opposite"], **result))
    packet = dict(
        seed=SEED,
        opening=cold.fingerprint(),
        planSHA256=sha256((HERE / "PLAN.md").read_bytes()).hexdigest(),
        parentSHA256=sha256((HERE / "opening.json.gz").read_bytes()).hexdigest(),
        rows=rows,
        rays=rays,
    )
    encoded = json.dumps(packet, separators=(",", ":")).encode()
    assert encoded == gzip.decompress((HERE / "flights.json.gz").read_bytes())
    for opposite in (True, False):
        group = [r for r in rows if r["opposite"] == opposite]
        print(
            opposite,
            Counter(
                (
                    r["unequalAtFirst"],
                    bool(r["unequalBooks"]),
                    r["anyNewDetector"],
                    bool(r["onward"]),
                )
                for r in group
            ),
            sum(r["steps"] for r in group),
            min(r["steps"] for r in group),
            max(r["steps"] for r in group),
        )
        print(
            [
                (r["b"], r["a"], r["r"], r["steps"], r["unequalBooks"], r["onward"][:1])
                for r in group
                if r["onward"]
            ][:4]
        )


if __name__ == "__main__":
    main()
