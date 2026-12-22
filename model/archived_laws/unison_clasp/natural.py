"""2a · Receiver 0 reads every active edge on the random L0 panels.

Active writes are indexed on each originating home, π/(6 ln 3) per free
turn. Infer the signed port angle from Radial.predict_turn. This assumes
the ray calibration and reconstructs the close baseline from the initial
offers and delivered transfers. It never uses the hand signs. This is a
test of the closing channel under that calibration. Independent hand
tomography and the source of the reserve are separate questions.
"""

import json

import numpy as np

from ..chime import ports
from ..unison_loom import reader as field
from ..unison_reply import front, packet
from . import acquire

ERROR = 1e-3


def central(e):
    return e[:, :3, :3].trace(axis1=1, axis2=2).imag


def infer(x, d, close, baseline):
    """The signed angle is undetermined from the close when x vanishes."""
    if np.any(x == 0):
        raise ValueError("blind common reading")
    return (close - baseline) * d / x / np.sqrt(3)


def energy(traces, electric):
    """L0 kinetic and pentagonal loop calibration from Knot recoil/memory.py."""
    return np.vdot(electric, electric).real / 10 + 1.2 * np.sum(
        1 - traces[:, [0, 2]].sum(axis=1) / 5
    )


def contacts(info, tape):
    """Rebuild the field by prefix/suffix loop derivatives and Taylor drift."""
    mesh = field.layout(info)
    g = front._gains(mesh, front._words(info), tape["lab"])
    electric = np.zeros_like(ports.H[mesh.port])
    for k, gain in enumerate(g):
        m = central(electric)
        lo, hi = tape["lo"][k], tape["hi"][k]
        x, d = (lo + hi) / 2 - m, (lo - hi) / 2
        raw = x**2 + d**2
        reserve = 1 + 2 * np.abs(m)
        if k == 0:
            powered = d * np.sqrt((raw + reserve) / (3 * raw))
            links = field.pulses(ports.H[mesh.port], powered)
            traces, gradient = field.loops_and_gradient(mesh, links)
        before = energy(traces, electric)
        electric += gain[:, None, None] * field.Y - field.H * gradient
        links = links @ field.drift(electric)
        traces, gradient = field.loops_and_gradient(mesh, links)
        baseline = central(electric)
        close = tape["close"][k]
        angle = infer(x, d, close, baseline)
        if not np.all(np.isfinite(angle) & (angle * d > 0)):
            raise ValueError("invalid signed contrast")
        y = close - baseline
        debit = (raw + reserve - y**2 - 3 * angle**2) / 12
        impulse = ((m + gain) ** 2 - m**2) / 12
        # Exact enclosure for changing just the recorded close by ±ERROR.
        price = (1 + (d / x) ** 2) / 12
        low = (raw + reserve) / 12 - price * (abs(y) + ERROR) ** 2
        high = (raw + reserve) / 12 - price * np.maximum(0, abs(y) - ERROR) ** 2
        yield dict(
            whole=energy(traces, electric) - before,
            gain=gain,
            raw=raw / 12,
            reserve=reserve / 12,
            debit=debit,
            impulse=impulse,
            central_change=(baseline**2 - m**2) / 12,
            low=low,
            high=high,
            angle_error=ERROR * abs(d / x) / np.sqrt(3),
        )


def summarize(rows, control):
    data = [r for info, tape in rows for r in contacts(info, tape)]

    def column(name):
        return np.concatenate([r[name] for r in data])

    transferred = column("gain") != 0
    debit, work = column("debit"), column("impulse")
    expected, rival = (
        (np.zeros_like(work), work) if control else (work, np.zeros_like(work))
    )
    error = abs(debit - expected)
    incompatible = (rival < column("low")) | (rival > column("high"))
    # Compare the observed debit interval to the entire field change on
    # each write. Vary only the closing readouts, keeping the path fixed.
    outside = sum(not r["low"].sum() <= r["whole"] <= r["high"].sum() for r in data)
    return dict(
        summed_whole_field_change=float(sum(r["whole"] for r in data)),
        whole_field_excluded_writes=outside,
        starts=len(rows),
        initial_consents=sum(i["passes"] == 0 for i, _ in rows),
        writes=len(data),
        contacts=len(work),
        transfers=int(transferred.sum()),
        positive=int((work > 0).sum()),
        negative=int((work < 0).sum()),
        summed_raw=float(column("raw").sum()),
        summed_reserve=float(column("reserve").sum()),
        peak_reserve=float(column("reserve").max()),
        summed_probe_debit=float(debit.sum()),
        summed_impulse=float(work.sum()),
        summed_central_change=float(column("central_change").sum()),
        max_debit_error=float(error.max()),
        max_angle_error_at_allowance=float(column("angle_error").max()),
        rival_excluded=int(incompatible.sum()),
        rival_unresolved_transfers=int((transferred & ~incompatible).sum()),
    )


def report():
    panels = [[], []]
    for (_, _, mode, _, control), probe, (i, t, _) in acquire.load("fit"):
        if mode == "random":
            if probe is not None:
                raise ValueError("unexpected threshold")
            panels[control].append((i, t))
    return dict(
        receipt=packet.digest(acquire.paths("fit")[0]),
        field_reader=packet.digest(acquire.HERE / "../unison_loom/reader.py"),
        close_only_allowance=ERROR,
        active=summarize(panels[0], False),
        undepleted=summarize(panels[1], True),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
