"""Version ancestry and appointment paths at the first changed loop report."""

from hashlib import sha256
from io import BytesIO
import json
from zipfile import ZipFile

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...unison.candidate import appointments
from ...unison_shuttle.law import priority
from ..seat_stress import cross, cross_run, volume_run

HOMES = (105, 107, 110, 242)
LAUNCH = ("opening", "meeting", "close")


def check(ok, why):
    if not ok:
        raise ValueError(why)


def packets(source):
    """Compact extractions from complete receipts. Do not simulate."""
    manifest = json.loads((source.VIEW / "manifest.json").read_bytes())
    rows = manifest.pop("cases")
    check(manifest == source.pin() and list(rows) == list(source.BOOK), "manifest")
    with ZipFile(source.VIEW / "recordings.zip") as archive:
        for k, setting in source.BOOK.items():
            meta = rows[k]
            seals = meta["seals"]
            data = archive.read(k + ".npz")
            check(
                meta["setting"] == list(setting)
                and sha256(data).hexdigest() == meta["file"],
                "wrong panel",
            )
            check(
                [s["receiver"] for s in seals] == [0, 319, 104, 105, 107, 242]
                and len({s["active_sha256"] for s in seals}) == 1
                and all(s["last_repair"] == meta["writes"] < s["seal"] for s in seals),
                "receivers",
            )
            with np.load(BytesIO(data), allow_pickle=False) as packet:
                yield k, (dict(packet), meta["writes"])


def differences(a, b, d, faces):
    """Record all origin changes through 3, including byte differences."""
    check(
        cross.identical(a["header"], b["header"])
        and cross.identical(a["consent"], b["consent"]),
        "initial history or stops",
    )
    change = np.zeros((3, len(faces)), bool)
    for key in ("word", "lab", "sign", "lo", "hi", "close", "rate"):

        def delta(data):
            values = np.ascontiguousarray(data[key][:3])
            return values.view("u1").reshape(*values.shape[:2], -1)

        diff = (delta(a) != delta(b)).any(2)
        if key == "rate":
            change |= diff[:, faces].any(2)
        elif key in ("lo", "hi", "close"):
            change |= (diff.astype(int) @ abs(d).T) > 0
        else:
            change |= diff
    return change


def orders(base, p):
    """Derive 4 from the last loads and closings. Check 1–3 first."""
    result = []
    for t in range(4):
        if t == 0:
            visits = np.array(base[0])
        else:
            loads = p["word"][t - 1, :, -1] // 3 % 3
            visits = np.array(priority(base, loads, p["close"][t - 1])[0])
        if t < 3:
            check(np.array_equal(p["lab"][t], visits), "order")
        result.append(visits)
    return result


def opportunities(labels, ends):
    """Every appointment can relay a signal. Use only recorded local order."""
    n = len(labels[0])
    active = np.zeros((n, 3), bool)
    hits = np.zeros((n, 3), int)
    active[ends, 0] = True
    for t, lab in enumerate(labels, 1):
        next_slot = np.zeros(n, int)
        while (next_slot < 3).any():
            u = np.flatnonzero(next_slot < 3)
            v = lab[u, next_slot[u]]
            paired = u[lab[v, next_slot[v]] == u]
            check(len(paired) > 0, "cyclic order")
            other = lab[paired, next_slot[paired]]
            if t == 1 and np.any((paired == ends[0]) & (other == ends[1])):
                active[ends, 1] = True
            active[paired] |= active[other]
            next_slot[paired] += 1
        if t == 1:
            active[ends, 2] = True
        hits[active & (hits == 0)] = t
    return hits


def comparison(edge, base, alt, geometry):
    mesh, d, dist, faces, sites, ballot = geometry
    a, na = base
    b, nb = alt
    eligible = all(cross.history(a, b, d, sites, faces).values())
    diff = differences(a, b, d, faces)
    ends = mesh.pair[edge]
    lab = [orders(ballot, p) for p in (a, b)]
    results = [opportunities(v, ends) for v in lab]
    check(all(np.all(p["lo"][3] != p["hi"][3]) for p in (a, b)), "tie")
    slot_match = np.array_equal(lab[0][3], lab[1][3])
    win_match = np.array_equal(a["lo"][3] > a["hi"][3], b["lo"][3] > b["hi"][3])
    out = {}
    for h in HOMES:
        near = [int(dist[h, k].min()) for k in diff]
        first = min(t + r for t, r in enumerate(near, 1))
        source = int(min(dist[h, ends]))
        dr = a["rate"][3, faces[h]] - b["rate"][3, faces[h]]
        out[str(h)] = dict(
            nearest=near,
            origins=[
                np.flatnonzero(k & (dist[h] == r)).tolist()
                for k, r in zip(diff, near, strict=True)
            ],
            strict_same=first > 4,
            offers4_same=all(
                cross.identical(a[k][3, d[h] != 0], b[k][3, d[h] != 0])
                for k in ("lo", "hi")
            ),
            earlier_change_by=first,
            source_record=1 + source,
            nested_copy=1 + 2 * source if 1 + 2 * source <= min(na, nb) else None,
            changed_rings=faces[h][np.any(dr != 0, axis=1)].tolist(),
            norm=float(np.linalg.norm(dr)),
            paths=[r[h].tolist() for r in results],
        )
    return dict(
        eligible=eligible,
        orders4_same=slot_match,
        winners4_same=win_match,
        counts=diff.sum(1).tolist(),
        homes=out,
    )


def summarize(rows):
    out = {}
    for h in map(str, HOMES):
        cases = [r["homes"][h] for r in rows if r["eligible"]]
        hit = [p for p in cases if p["norm"] > 1e-10]
        check(all(p["norm"] == 0 or p["norm"] > 1e-10 for p in cases), "small change")
        out[h] = dict(
            total=len(cases),
            nearest=sorted(set(tuple(p["nearest"]) for p in cases)),
            strict_same=sum(p["strict_same"] for p in cases),
            offers4_same=sum(p["offers4_same"] for p in cases),
            loop_change=len(hit),
            min_norm=min((p["norm"] for p in hit), default=0),
            max_norm=max((p["norm"] for p in hit), default=0),
            import_labels=sorted({p["earlier_change_by"] for p in cases}),
            treatment_labels=sorted({p["source_record"] for p in cases}),
            returns=sorted({p["nested_copy"] for p in cases if p["nested_copy"]}),
            paths_by_four={
                label: sum(p["paths"][1][i] > 0 for p in cases)
                for i, label in enumerate(LAUNCH)
            },
            path_changes=sum(p["paths"][0] != p["paths"][1] for p in cases),
        )
    return out


def report():
    first = dict(packets(cross_run))
    second = dict(packets(volume_run))
    original = [first[f"0{i}"] for i in range(8)]
    info = json.loads(original[0][0]["header"].item())
    mesh, d, _, sites, _ = cross.geometry(info)
    dist = shortest_path(abs(d) @ abs(d).T, directed=False, unweighted=True).astype(int)
    geometry = mesh, d, dist, np.array(info["faces"]), sites, appointments(info)
    panels = {}
    for edge, data in ((408, first), (436, second)):
        rows = []
        for j, dose in enumerate(cross_run.STEPS[1:], 1):
            for mask, base in enumerate(original):
                key = f"{j}{mask}"
                case = comparison(edge, base, data[key], geometry)
                rows.append(dict(key=key, dose=dose, mask=mask, **case))
        panels[str(edge)] = dict(
            source=mesh.pair[edge].tolist(), summary=summarize(rows), rows=rows
        )
    return dict(path_columns=LAUNCH, panels=panels)


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
