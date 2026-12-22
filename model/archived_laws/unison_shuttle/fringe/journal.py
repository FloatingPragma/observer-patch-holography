"""Receipt and comparison of extra local journals on the original delivery graph."""

from hashlib import sha256
import json
import numpy as np
from .probe import N, opening, commit
from .run import HERE, ORIGINAL, PIN, digest, records
from ...chime import delivery, memory, sphere
from ...unison import versions, observer

ROOT = HERE / "sample"
MANIFEST = "6671baba670eab7bb5fabf2d871af104dabee676346e8ab8c217c4c692e3178a"


def manifest():
    if (
        digest(ROOT / "manifest.json") != MANIFEST
        or digest(ORIGINAL / "manifest.json") != PIN
    ):
        raise ValueError("changed measurements")
    meta = json.loads((ROOT / "manifest.json").read_bytes())
    prior = json.loads((ORIGINAL / "manifest.json").read_bytes())
    if (
        meta["native"] != PIN
        or meta["trials"] != N
        or meta["fringe_plan"] != digest(HERE / "PLAN.md")
        or any(meta[k] != v for k, v in prior.items())
        or set(meta["measurements"]) != set(meta["cases"])
    ):
        raise ValueError("unmatched preparation")
    return meta


def packets(log, tape, book, counts):
    slot = memory.chart(log)[2]
    for pkt in observer.packets(log, tape, book):
        i = pkt["home"]
        yield dict(
            pkt,
            misses=counts["misses"][:, slot[i]],
            dark=counts["dark"][:, pkt["face"]],
            probe_roots=counts["roots"][:, i],
        )


def decode(inbox):
    info, tape, hands, native = records.decode(inbox)
    ordered = sorted(inbox, key=lambda r: r["home"])
    edges, corners, slot, _ = memory.chart(info)
    T = info["passes"]
    m = np.full((T, len(edges), 2), -1, int)
    d = np.full((T, len(corners)), -1, int)
    for i, p in enumerate(ordered):
        for k, a, ids in (("misses", m, slot[i]), ("dark", d, p["face"])):
            x = p[k]
            if x.dtype != "<u2" or x.shape != a[:, ids].shape or np.any(x > N):
                raise ValueError("invalid count")
            if np.any((a[:, ids] >= 0) & (x != a[:, ids])):
                raise ValueError("shared counts disagree")
            a[:, ids] = x
    if (m < 0).any() or (d < 0).any():
        raise ValueError("missing measurements")
    m, d = m.astype("<u2"), d.astype("<u2")
    flags = info["stop_flags"]
    journal = versions.Versions(info, flags[0], hands)
    side = opening(journal.root)
    for p in ordered:
        roots = p.get("probe_roots")
        if (
            not isinstance(roots, np.ndarray)
            or roots.shape != (T, 32)
            or roots.dtype != "u1"
        ):
            raise ValueError("invalid probe roots")
    saved = np.stack([p["probe_roots"] for p in ordered], axis=1)
    code = sphere._codes(info)
    for t in range(T):
        journal.repair(
            code[:, 3 * t : 3 * t + 3],
            *(tape[k][t] for k in ("lo", "hi", "rate", "close")),
            flags[t + 1],
            tape["lab"][t],
        )
        side = commit(
            side, journal.links, journal.root, m[t, slot], d[t, journal.faces]
        )
        if not np.array_equal(saved[t], side):
            raise ValueError("uncommitted count")
    return (
        info,
        tape,
        dict(misses=m, dark=d),
        native,
        sha256(side.tobytes()).hexdigest(),
    )


def receive(meta, key, all_homes=True):
    row = meta["cases"][key]
    base = ORIGINAL / key
    target = ROOT / key / "counts.npz"
    if digest(target) != meta["measurements"][key] or any(
        digest(base / k) != v for k, v in row["files"].items()
    ):
        raise ValueError("changed payload")
    log = json.loads((base / "home.json").read_bytes())
    with (
        np.load(base / "pass.npz") as t,
        np.load(base / "versions.npz") as b,
        np.load(target) as x,
    ):
        tape, book, counts = dict(t), dict(b), dict(x)
    T = log["passes"]
    edges, corners, slots, _ = memory.chart(log)
    spec = {
        "misses": ((T, len(edges), 2), "<u2"),
        "dark": ((T, len(corners)), "<u2"),
        "roots": ((T, len(slots), 32), "u1"),
    }
    if counts.keys() != spec.keys() or any(
        counts[k].shape != shape or counts[k].dtype != dtype
        for k, (shape, dtype) in spec.items()
    ):
        raise ValueError("invalid detector archive")
    versions.audit(log, tape, book)
    local = list(packets(log, tape, book, counts))
    n = len(local)
    receipts = {}
    for h in range(n) if all_homes else (0, n - 1):
        inbox, routes = delivery.receive(log, local, h)
        # Each delivered handle is the actual immutable origin packet. Check
        # the entire set at each home. Decode the set afresh at both extremes.
        ordered = sorted(inbox, key=lambda p: p["home"])
        if len(ordered) != n or any(
            packet is not local[i] for i, packet in enumerate(ordered)
        ):
            raise ValueError("missing origin")
        if h in (0, n - 1):
            info, measurements, observations, native, side = decode(inbox)
            if h == 0:
                common = (native, side)
            if common != (native, side):
                raise ValueError("receivers disagree")
        T = info["passes"]
        arrived = T + routes[-1][1]
        if book["seal"][h] != arrived + 1 or "seed" in info or T != row["writes"]:
            raise ValueError("wrong seal or header")
        versions.check_seal(
            routes,
            T,
            h,
            book["active_root"][h],
            native,
            book["hand"][arrived, h],
            book["local_root"][h],
        )
        # Bind the new report to the recipient's native seal, not vice versa.
        seal = sha256(book["local_root"][h].tobytes() + bytes.fromhex(side)).hexdigest()
        receipts[str(h)] = [arrived + 1, seal]
    return (
        info,
        measurements,
        observations,
        dict(native=native, extra=side, receivers=receipts),
    )


def cases():
    meta = manifest()
    seals = json.loads((ROOT / "receipts.json").read_bytes())
    for key in meta["cases"]:
        info, tape, counts, check = receive(meta, key, all_homes=False)
        row = seals[key]
        if any(row[k] != check[k] for k in ("native", "extra")) or any(
            row["receivers"][k] != v for k, v in check["receivers"].items()
        ):
            raise ValueError("changed receipt")
        yield key, info, tape, counts


if __name__ == "__main__":
    meta = manifest()
    receipts = {k: receive(meta, k)[-1] for k in meta["cases"]}
    (ROOT / "receipts.json").write_text(json.dumps(receipts, indent=1) + "\n")
    print(len(receipts), sum(len(r["receivers"]) for r in receipts.values()))
