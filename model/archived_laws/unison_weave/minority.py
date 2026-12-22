"""Project recorded rate increments on one uniquely traceable load path."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from ..chime import sphere
from ..unison import candidate, reader
from ..unison.round_screen import geometry, law as arc
from ..unison_dwell import read
from ..unison_dwell.boundary import observations
from ..unison_tide.read import exposure
from .law import BOOKINGS

HERE = Path(__file__).parent


def path(info, signs):
    """Use the opening minority, breaking a tie towards 0. No tag before uniqueness."""
    visits, order, sides, *_ = candidate.appointments(info)
    if visits != info["partners"]:
        raise ValueError("contact order")
    T, N = signs.shape
    lo, hi = np.array(order).T
    slot = [visits[i].index(j) for i, j in order]
    words = sphere._codes(info).reshape(N, T, 3).astype(int)
    opened = (words[:, :, 0] // 27).T
    c = words[lo, :, slot].T
    a, b = c // 27, c // 9 % 3
    flux = c // 3 % 3 - a
    # Gain of the lower-numbered home. The private sign belongs to the
    # home receiving a unit, even if a later comparison moves it on.
    gain = np.where(flux > 0, signs[:, lo], signs[:, hi])
    if np.any((flux != 0) & (abs(gain) != 1)):
        raise ValueError("missing receiver sign")
    z = 0 if sum(info["initial_loads"]) >= N else 2
    eligible = (opened == z).sum(axis=1) == 1
    move = eligible[:, None] & (a+b == 1+z) & (flux != 0)
    trail = []
    origin = current = terminal = None
    for t in np.flatnonzero(eligible):
        home = int(np.flatnonzero(opened[t] == z)[0])
        if origin is None:
            origin = current = home
        if current != home or terminal is not None:
            raise ValueError("discontinuous track")
        destinations = []
        involved = ((a[t] == z) | (b[t] == z)) & (flux[t] != 0)
        for k in np.flatnonzero(involved):
            source, target = order[k] if a[t, k] == z else order[k][::-1]
            if current != source or terminal is not None:
                raise ValueError("wrong transfer origin")
            if move[t, k]:
                destinations.append(target)
                current = target
            elif a[t, k]+b[t, k] == 2:
                terminal = target
            else:
                raise ValueError("invalid contact")
        trail.append(destinations)
    if trail and (terminal is None or not eligible[-len(trail):].all()):
        raise ValueError("missing terminal comparison")
    track = dict(load=z, first_write=T-len(trail)+1 if trail else None,
                 origin=origin, destinations=trail, terminal_partner=terminal,
                 unique_writes=len(trail), moves=int(move.sum()),
                 scored_moves=int(move[1:].sum()), negative_sign_moves=int((move & (gain < 0))[1:].sum()))
    inverse = np.argsort(sides)
    return track, flux[:, inverse], gain[:, inverse], move[:, inverse]


def projection(G, m2, edges, d, rate, opened, C, drive, v):
    """g minus nominal force, projected on v. Keep adjacent rate error covariance."""
    h, s = arc.H, arc.S
    v = v.copy()
    if len(v):
        v[0] = 0.  # A first increment needs two reports.
    grad = v[1:] @ G.T
    mid = .5 * (d[1:]+d[:-1])
    Mv = h * ((grad * mid[:, edges].mean(axis=2)) @ G + m2*v[1:])
    I = float(np.sum(v*v))
    S = (float(np.sum(v[1:] * (np.diff(rate, axis=0)-drive[1:]))
               + np.sum(Mv*opened[1:])) + I)
    V = (np.sum(np.diff(v, axis=0)**2) + (v[-1] @ v[-1] if len(v) else 0))/(2*s)
    V += s/2 * (np.sum(grad**2) + m2*I) + np.sum((Mv @ C)*Mv)
    return dict(I=I, S=S, V=float(V), background=float(np.sum(v*(drive-v))))


def estimate(stats):
    """One gain shared across the specified trials, conditional on the compared paths."""
    total = {k: sum(row[k] for row in stats) for k in ("I", "S", "V", "background")}
    I, S, V = total["I"], total["S"], total["V"]
    if not I:
        return dict(**total, gain=None)
    sd = np.sqrt(V)
    return dict(**total, gain=S/I, se=sd/I,
                interval95=[(S-1.959963984540054*sd)/I, (S+1.959963984540054*sd)/I],
                z_zero=S/sd, z_unit=(S-I)/sd, raw_over_sd=(S+total["background"])/sd,
                log_unit_vs_zero=I*(S-I/2)/V, log_unit_vs_minus_one=2*I*S/V)


def trial(folder, law, record):
    info, tape, signs, receipts = read.receive(folder)
    if (receipts != record["receipts"] or tape["rate"][:, :, 3].any()
            or (0 in info["final_loads"] and 2 in info["final_loads"])):
        raise ValueError("unexpected preparation")
    if law not in ("tide", "weave") or ("lab" in tape) != (law == "tide") or (
            "lab" in tape and tape["lab"].size):
        raise ValueError("instrument mismatch")
    c = geometry.chart(info["faces"])
    G, m2 = read.matrices(c)
    rate = tape["rate"][:, :, 1]
    track, raw, sign, move = path(info, signs)
    direct = reader.verify(info, dict(lo=tape["lo"], hi=tape["hi"],
                                      rate=rate, close=tape["close"]))[0]
    np.testing.assert_array_equal(raw, direct)
    _, C, opened, _ = observations(c, G, m2, tape)
    d = np.ones_like(rate)
    if law == "tide":
        u = exposure(info, c)[:, :, 0]
        d = expit(-np.sqrt(1+np.arange(len(rate)))[:, None]*u)
    source = raw if law == "tide" else raw*sign
    drive = source @ G
    tests = dict(moves=(source*move) @ G)
    if law == "weave":
        # At gain zero only the tracked moves lose the private multiplier.
        tests["sign"] = ((source-raw)*move) @ G
    scores = {k: estimate([projection(G, m2, c.edges, d, rate, opened, C, drive, v)])
              for k, v in tests.items()}
    return dict(key=folder.name, level=info["level"], writes=len(rate), receipts=receipts,
                track=track, scores=scores)


def panel(law, root, name):
    manifest = root / ("manifest.json" if name == "records" else "repeat_manifest.json")
    data = manifest.read_bytes()
    table = json.loads(data)
    if law == "weave" and set(table) != {f"L{l}-{seed}" for l, seed in BOOKINGS}:
        raise ValueError("incomplete Weave panel")
    rows = [trial(root/name/key, law, ref) for key, ref in table.items()]
    def summary(items):
        totals = {k:sum(r["track"][k] for r in items)
                  for k in ("unique_writes", "moves", "scored_moves", "negative_sign_moves")}
        scores = {k:estimate([r["scores"][k] for r in items]) for k in rows[0]["scores"]}
        return dict(trials=len(items), writes=sum(r["writes"] for r in items),
                    tagged=sum(bool(r["track"]["unique_writes"]) for r in items),
                    scores=scores, **totals)
    longest = max(rows, key=lambda row: row["writes"])
    return dict(law=law, manifest_sha256=sha256(data).hexdigest(), trials=rows,
                all=summary(rows), longest=longest["key"],
                by_level={str(level): summary([r for r in rows if r["level"] == level])
                          for level in sorted({r["level"] for r in rows})},
                without_longest=summary([r for r in rows if r is not longest]),
                level_without_longest=summary([r for r in rows if r is not longest and
                                                r["level"] == longest["level"]]))


def report():
    tide = HERE.parent / "unison_tide"
    return dict(tide=panel("tide", tide, "records"),
                tide_repeat=panel("tide", tide, "repeat"),
                weave=panel("weave", HERE, "records"))


if __name__ == "__main__":
    out = report()
    for key, item in out.items():
        print(key, item["all"])
    HERE.joinpath("minority.json").write_text(json.dumps(out, indent=2, allow_nan=False)+"\n")
