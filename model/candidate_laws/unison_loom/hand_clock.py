"""Do alternative clocks predict the recorded hand signs at the same visits?"""
import json

import numpy as np

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from . import reader, tick
from .law import BOOKINGS, HERE
from .score import WINDOW


def addresses(faces):
    """Extend the address rule for home 0 in TICK.md to every home."""
    degree = np.bincount(np.ravel(faces))
    return np.array([min(i for i in row if degree[i] == 6) for row in faces])


def increments(rate, corners):
    """Observed clock control. Each corner uses only its own prefix."""
    values = tick.measure(rate[:, :, 2:])
    counts = np.column_stack([tick.counter(np.cumsum(q)) for q in values.T])
    return np.diff(counts[:, corners], axis=0, prepend=0)


def predict(info, difference, measured_ticks):
    """Forecast from contacts, contrasts and one separate tick control. No signs."""
    mesh = reader.layout(info)
    corners = addresses(info["faces"])
    n = min(info["passes"], WINDOW)
    word = sphere._codes(info).reshape(mesh.n, -1, 3)[:, :n].astype(int)
    changed = word//27 != word//3 % 3
    odd = (word//27 + word//9 % 3) % 2 == 1
    ask = changed.any(axis=2).T
    swap = changed & odd
    stay = ask & ~swap.any(axis=2).T
    moved = swap[mesh.pair[:, 0], :, mesh.slot[:, 0]].T
    diff = difference[:n]
    public = dict(lo=diff/2, hi=-diff/2)
    ref = reader.replay(info, public, ask, stop=WINDOW, report=True)
    height = np.linalg.norm(ref["loop"][:, corners, 2:], axis=-1)/2
    if measured_ticks.shape != ask.shape or not np.isin(measured_ticks, [0, 1]).all():
        raise ValueError("one tick at most per active write")
    if not (0 < height.mean() and height.max() <= 1+1e-9):
        raise ArithmeticError("invalid height")
    rates = dict(height=height, squared=height**2, zero=np.zeros_like(height),
                 equal_total=height/height.mean(), counted=measured_ticks)
    pred = {"ordinary": ref["prob"], **{k: np.zeros_like(height) for k in rates}}
    rays = {k: np.tile(reader.RESET, (mesh.n, 1)) for k in rates}
    generators = ports.H[mesh.port]
    for t in range(n):
        turns = reader.pulses(generators, np.sqrt(reader.S)*diff[t]/2)
        for name, rate in rates.items():
            # hands() itself applies -pi/6 before transport. Replace that
            # increment by -pi*rate/6 at the home holding the incoming hand.
            rays[name][:, 3:] *= np.exp(1j*np.pi/6*(1-rate[t, :, None]))
            pred[name][t, ask[t]] = reader.hands(mesh, rays[name], turns, ref["U"][t],
                                                 moved[t], ask[t], True)
    return dict(ask=ask, stay=stay, height=height, prob=pred)


def contrast(y, p, q):
    """Finite Bernoulli log ratio, its conditional moments and affinity."""
    if np.any((p <= 0) | (p >= 1) | (q <= 0) | (q >= 1)):
        raise ValueError("log score needs strictly interior probabilities")
    yes, no = np.log(p/q), np.log((1-p)/(1-q))
    def moments(r):
        return [float(np.sum(r*yes+(1-r)*no)),
                float(np.sqrt(np.sum(r*(1-r)*(yes-no)**2)))]
    affinity = np.sqrt(p*q)+np.sqrt((1-p)*(1-q))
    return dict(nats=float(np.sum(np.where(y, yes, no))),
                ordinary=moments(p), alternative=moments(q),
                neg_log_affinity=float(-np.log(affinity).sum()),
                brier=float(np.mean((q-y)**2)))


def panel(rows):
    y = np.concatenate([v[0] for v in rows])
    probabilities = {k: np.concatenate([v[1][k] for v in rows]) for k in rows[0][1]}
    p = probabilities.pop("ordinary")
    return dict(n=len(y), plus=int(y.sum()), ordinary_brier=float(np.mean((p-y)**2)),
                controls={k: contrast(y, p, q) for k, q in probabilities.items()})


def trial(key):
    info, tape, signs, receipts = receive(HERE/"records"/key)
    if receipts != json.loads((HERE/"manifest.json").read_text())[key]["receipts"]:
        raise ValueError("different delivery")
    public = {k: info[k] for k in ("faces", "level", "partners", "passes",
                                    "initial_loads", "records", "records_sha256")}
    diff = tape["lo"][:WINDOW]-tape["hi"][:WINDOW]
    counted = increments(tape["rate"][:WINDOW], addresses(public["faces"]))
    pred = predict(public, diff, counted)
    observed = signs[:WINDOW]
    if not np.array_equal(pred["ask"], observed != 0):
        raise ValueError("trigger mask mismatch")
    def take(mask):
        return observed[mask] > 0, {k: p[mask] for k, p in pred["prob"].items()}
    return dict(active_sha256=receipts[0]["active_sha256"], writes=len(observed),
                mean_height=float(pred["height"].mean()), all=take(pred["ask"]),
                stay=take(pred["stay"]),
                home0=take(pred["ask"] & (np.arange(observed.shape[1]) == 0)))


def run():
    rows = {f"L{l}-{s}": trial(f"L{l}-{s}") for l, s in BOOKINGS}
    book = json.loads((HERE/"manifest.json").read_text())
    omit = max(rows, key=lambda k: book[k]["writes"])
    individual = {k: dict(active_sha256=d["active_sha256"], writes=d["writes"],
                          mean_height=d["mean_height"], **panel([d["all"]]))
                  for k, d in rows.items()}
    out = dict(window=WINDOW, omit=omit, individual=individual)
    for label, level in (("L1", 1), ("L2", 2), ("shorter", 2)):
        group = [d for k, d in rows.items() if k.startswith(f"L{level}-")
                 and (label != "shorter" or k != omit)]
        out[label] = {name: panel([d[name] for d in group]) for name in ("all", "stay", "home0")}
    return out


if __name__ == "__main__":
    result = run()
    (HERE/"hand_clock.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
