"""Travelling charges in Spindle. Read the marks and both detector addresses."""
from hashlib import sha256
import json

import numpy as np

from ..unison_loom import exchange_sum as es
from . import clock
from .clock import HERE, LOW, RHO, STOP

MANIFEST = "ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767"
TURN = 2*np.pi
FIELDS = [("write", int), ("origin", int), ("end", int), ("age", int),
          ("hops", int), ("opening", int), ("closing", int), ("plus", bool)]


def bookings():
    raw = (HERE/"manifest.json").read_bytes()
    if sha256(raw).hexdigest() != MANIFEST:
        raise ValueError("unrecognized Spindle settings")
    return json.loads(raw)


def delivery(key):
    pin = bookings()[key]
    folder = HERE/"records"/key
    for name in ("home.json", "pass.npz", "versions.npz"):
        if sha256((folder/name).read_bytes()).hexdigest() != pin["files"][name]:
            raise ValueError("wrong release")
    info, tape, signs, receipts = clock.receive(folder)
    if receipts != pin["receipts"]:
        raise ValueError("wrong deliveries")
    return info, tape, signs


def traces(info, signs):
    """Trace every reset interval of every hand, using only the load words."""
    mesh = clock.reader.layout(info)
    n = mesh.n
    words = clock.sphere._codes(info).reshape(n, -1, 3).astype(int)
    owners = np.arange(n)
    previous = np.zeros(n, int)
    rows = []
    for t, (write, sign) in enumerate(zip(words.transpose(1, 0, 2), signs, strict=True)):
        start = write[:, 0]//27
        end = write[:, -1]//3 % 3
        asked = (write//27 != write//3 % 3).any(axis=1)
        if not np.array_equal(asked, sign != 0):
            raise ValueError("missing sign")
        source, hops = owners.copy(), np.zeros(n, int)
        for group in mesh.visits:
            left, right = mesh.pair[group].T
            codes = write[left, mesh.slot[group, 0]]
            exchanged = (codes//27 != codes//3 % 3) & ((codes//27+codes//9 % 3) % 2 == 1)
            i, j = left[exchanged], right[exchanged]
            source[i], source[j] = source[j], source[i]
            hops[i], hops[j] = hops[j]+1, hops[i]+1
        if np.any((hops > 0) & ~asked) or np.any((source != owners) & ~asked):
            raise ValueError("unreported transfer")
        h = owners[asked]
        origin = source[h]
        rows.extend(zip(np.full(len(h), t+1), origin, h, t+1-previous[origin], hops[h],
                        start[origin]-1, end[h]-1, sign[h] > 0, strict=True))
        previous[h] = t+1
    return np.array(rows, FIELDS), previous


def select(rows):
    """One crossing each way, same write. Charge and single survive."""
    lookup = {(r["write"], r["end"]):i for i, r in enumerate(rows)}
    out = []
    for i, a in enumerate(rows):
        if a["hops"] != 1 or a["opening"] == 0 or a["opening"] != a["closing"]:
            continue
        j = lookup[a["write"], a["origin"]]
        b = rows[j]
        if (b["origin"] == a["end"] and b["hops"] == 1 and
                b["opening"] == b["closing"] == 0):
            out.append((i, j))
    result = np.asarray(out, int).reshape(-1, 2)
    if len(np.unique(result)) != result.size:
        raise ValueError("repeated exposure")
    return result


def responses(info, tape, signs, rows):
    """Split the ordinary plus amplitude into triplet and doublet at the nominal rate."""
    d = clock.design(info, tape["lo"][:STOP]-tape["hi"][:STOP], signs[:STOP])
    for key, col in [("write", "write"), ("end", "receiver"), ("age", "age"), ("plus", "plus")]:
        if not np.array_equal(rows[key], d[col]):
            raise ValueError("different hand")
    if not np.array_equal(rows["hops"] == 0, d["stay"]):
        raise ValueError("different crossing")
    a = d["poly"] @ np.exp(-1j*LOW*np.arange(STOP+1))
    b = d["high"]*np.exp(-1j*LOW*RHO*d["age"])
    z = np.zeros(len(rows), FIELDS+[("offset", float), ("cross", complex)])
    for name in rows.dtype.names:
        z[name] = rows[name]
    z["offset"] = abs(a)**2+abs(b)**2
    z["cross"] = 2*a.conj()*b
    return z


def panel():
    records = {}
    for key in bookings():
        if key.startswith("L2"):
            info, tape, signs = delivery(key)
            rows, _ = traces(info, signs)
            tested = rows[rows["write"] <= STOP]
            d = responses(info, tape, signs, tested)
            records[key] = d[select(tested)]
    return records


def measure(d, loss, depth=15, cutoff=100):
    """Cover the unknown extra doublet angle per write by closed intervals."""
    j = d["age"].sum(axis=1)
    delta = -TURN*RHO*loss
    threshold = np.log(cutoff)+1.e-6
    cells = [(0., TURN, 0)]
    accepted, kept = [], []
    while cells:
        a, b, level = cells.pop()
        value, _ = es.score(d, a*j+delta, b*j+delta, rate=0.)
        gain = float(value.sum())
        if gain >= threshold:
            accepted.append(gain)
        elif level == depth:
            kept.append([a, b])
        else:
            c = (a+b)/2
            cells.extend([(a, c, level+1), (c, b, level+1)])
    return dict(excluded=len(accepted), minimum=min(accepted, default=None), retained=sorted(kept))


def collect():
    records = panel()
    d = np.vstack(list(records.values()))
    results = {str(f): measure(d, f) for f in (1, 2)}
    # A specific unshifted calibration and the same rate with the sign of
    # the proposed charged delay reversed. Neither changes the settings.
    fixed = {str(f): float(es.score(d, -TURN*RHO*f, -TURN*RHO*f, rate=0.)[0].sum())
             for f in (0, 1, 2, -1)}
    return dict(records={k:dict(pairs=len(v), vacancy=int((v[:, 0]["opening"] < 0).sum()))
                         for k, v in records.items()}, all_windings=results, fixed=fixed)


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2, allow_nan=False))
