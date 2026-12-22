"""Acquire independent local and terminal records and infer both rates from counts."""

import argparse
import json
import math

import numpy as np
from predict import HERE, PHASES, compare, digest, gains, hand, projector, record

BANK = 2**38
LITERAL = 2**15
SEED = 202611291928
EPS = math.sqrt(math.log(2 * 10000 / 0.01) / (2 * BANK))
STOPS = (0, 1, 2, 4)


def brown(h, mode):
    rotations = h["rotations"][:1] if mode == "line" else h["rotations"]
    return np.mean([np.kron(r, r) for r in rotations], axis=0)


def prepare(h, mode, sign, phi=0):
    if mode == "cal":
        return projector(
            (h["axis"] + sign * np.exp(1j * phi) * h["rotating"]) / np.sqrt(2)
        )
    if mode == "line_off":
        return (projector(h["axis"]) + projector(h["rotating"])) / 2
    return h[mode][int(sign < 0)]


def timed(rho, transition, p_ref, m, p_drive=0.5):
    # The first physical capture appointment after the gate has a geometric
    # number of further source turns. The target registers each offered stock.
    identity = np.eye(9)
    step = identity - transition
    stock = np.linalg.solve(identity + p_drive * step, rho.ravel())
    for _ in range(m):
        stock = np.linalg.solve(identity + (p_drive / p_ref) * step, stock)
    return stock.reshape(3, 3)


def acquire(p_overlap, coeff, remote, rng, bank_size=BANK):
    overlap = float(np.clip(p_overlap, 0, 1))
    if not remote:
        return dict(terminal=int(rng.binomial(bank_size, overlap)))
    k = int(rng.binomial(bank_size, (1 - overlap) / 2))
    counts = [k]
    for g in coeff[:-1]:
        k = int(rng.binomial(k, g / 2))
        counts.append(k)
    return dict(negative=counts, terminal=int(rng.binomial(k, coeff[-1])))


def collection(
    h,
    p,
    gs,
    remote,
    rng,
    line_drive=0.5,
    duration_drive=0.5,
    stops=STOPS,
    bank_size=BANK,
):
    rows = {}
    for mode in ("cal", "line", "duration"):
        tr = None if mode == "cal" else brown(h, mode)
        by_stop = {}
        for m in [0] if mode == "cal" else stops:
            pairs = []
            for j, (phi, pr) in enumerate(zip(PHASES, h["analyzers"], strict=True)):
                signs = []
                for sign in (1, -1):
                    stock = prepare(h, mode, sign, phi)
                    if tr is not None and p is None:
                        stock = (np.linalg.matrix_power(tr, m) @ stock.ravel()).reshape(
                            3, 3
                        )
                    elif tr is not None:
                        stock = timed(
                            stock,
                            tr,
                            p,
                            m,
                            line_drive if mode == "line" else duration_drive,
                        )
                    signs.append(
                        acquire(
                            np.trace(stock @ pr).real, gs[j], remote, rng, bank_size
                        )
                    )
                pairs.append(signs)
            by_stop[str(m)] = pairs
        rows[mode] = by_stop
    return rows


def diff(pair, bank_size=BANK):
    return (pair[0]["terminal"] - pair[1]["terminal"]) / bank_size


def boxrat(x, y, ex=2 * EPS, ey=2 * EPS):
    if abs(y) <= ey:
        raise ArithmeticError("Calibration could not resolve either sign.")
    bounds = [a / b for a in (x - ex, x + ex) for b in (y - ey, y + ey)]
    return x / y, min(bounds), max(bounds)


def rates(rows, bank_size=BANK):
    contrast_error = 2 * math.sqrt(math.log(2 * 10000 / 0.01) / (2 * bank_size))
    c = [diff(r, bank_size) for r in rows["cal"]["0"]]
    if min(map(abs, c)) <= contrast_error:
        return dict(visible=False, calibration_contrasts=c)
    phases = []
    for m in (0, 1):
        d = [
            boxrat(diff(r, bank_size), cj, contrast_error, contrast_error)
            for r, cj in zip(rows["line"][str(m)], c, strict=True)
        ]
        z = complex(d[0][0], d[1][0])
        err = math.hypot(*(max(v - lo, hi - v) for v, lo, hi in d))
        if err >= abs(z):
            return dict(
                visible=False, calibration_contrasts=c, reason="unresolved line"
            )
        phases.append((np.angle(z), math.asin(err / abs(z))))
    w = math.remainder(phases[1][0] - phases[0][0], 2 * math.pi)
    dw = sum(t[1] for t in phases)
    base = [diff(r, bank_size) for r in rows["duration"]["0"]]
    j = int(np.argmax(np.abs(base)))
    if abs(base[j]) <= contrast_error:
        return dict(
            visible=False, calibration_contrasts=c, reason="unresolved duration"
        )
    # The simultaneous raw-bank bound also covers selection of the larger arm.
    a, lo, hi = boxrat(
        diff(rows["duration"]["1"][j], bank_size),
        base[j],
        contrast_error,
        contrast_error,
    )
    if not 0 < lo <= hi < 1 or not 0 < w - dw:
        return dict(visible=False, calibration_contrasts=c, reason="unresolved rate")
    return dict(
        visible=True,
        rad_per_tick=w,
        omega_99=[w - dw, w + dw],
        decay_per_tick=-math.log(a),
        decay_99=[-math.log(hi), -math.log(lo)],
        quadrature_for_duration=j,
        calibration_contrasts=c,
    )


def contrasts(a, b):
    if not (a["visible"] and b["visible"]):
        return dict(visible=False)
    wa, wb = a["rad_per_tick"], b["rad_per_tick"]
    ka, kb = a["decay_per_tick"], b["decay_per_tick"]
    al, ah = a["omega_99"]
    bl, bh = b["omega_99"]
    cl, ch = a["decay_99"]
    dl, dh = b["decay_99"]
    return dict(
        visible=True,
        s=wa / wb - 1,
        s_99=[al / bh - 1, ah / bl - 1],
        Q=(ka / kb) * (wb / wa),
        Q_99=[(cl / dh) * (bl / ah), (ch / dl) * (bh / al)],
    )


def raw_trials(h, p, gg, mode, m, j, rng):
    # Direct simulation of the registered pure histories, one service at a time.
    # Opposite-sector source partners guarantee a fair negative mark regardless
    # of the prepared source polarization. Disjoint null services can be skipped.
    source = prepare(h, mode, 1)
    ev, vec = np.linalg.eigh(source)
    assert ev[-1] > 1 - 1e-12
    psi = np.tile(vec[:, -1], (LITERAL, 1))
    counts = np.zeros(LITERAL, int)
    ref = np.zeros(LITERAL, int)
    late = np.zeros(LITERAL, int)
    log = []

    def update(ix):
        if mode == "line":
            psi[ix] = psi[ix] @ h["rotations"][0].T
        else:
            es = rng.integers(5, size=len(ix))
            for k, r in enumerate(h["rotations"]):
                sel = ix[es == k]
                psi[sel] = psi[sel] @ r.T
        counts[ix] += 1

    while (ref < m).any():
        ix = np.flatnonzero(ref < m)
        rt = rng.random(len(ix)) < p / (p + 0.5)
        ref[ix[rt]] += 1
        update(ix[~rt])
        if ix[0] == 0:
            log.append("receiver tick" if rt[0] else "source turn")
    pending = np.arange(LITERAL)
    while len(pending):
        u = rng.random(len(pending)) * (1 + 0.5 + p)
        update(pending[u < 0.5])
        late[pending[(u >= 0.5) & (u < 0.5 + p)]] += 1
        if pending[0] == 0:
            log.append(
                "source turn"
                if u[0] < 0.5
                else ("receiver tick" if u[0] < 0.5 + p else "link capture")
            )
        pending = pending[u < 0.5 + p]
    probe = h["analyzers"][j]
    overlap = np.einsum("ij,ij->i", psi.conj(), psi @ probe.T).real
    minus = rng.random(LITERAL) < np.clip((1 - overlap) / 2, 0, 1)
    signs = [int(minus.sum())]
    for g in gg[:-1]:
        late += rng.geometric(1 / (1 + p), size=LITERAL) - 1
        minus = minus & (rng.random(LITERAL) < g / 2)
        signs.append(int(minus.sum()))
    terminal = minus & (rng.random(LITERAL) < gg[-1])
    expected = float(
        (1 - np.trace(timed(source, brown(h, mode), p, m) @ probe).real)
        * np.prod(gg / 2)
    )
    assert abs(terminal.mean() - expected) < math.sqrt(
        math.log(2 * 100 / 0.01) / (2 * LITERAL)
    )
    return dict(
        trials=LITERAL,
        ref_stop=m,
        source_turns=int(counts.sum()),
        subsequent_receiver_ticks=int(late.sum()),
        actual_arrival_clock_mean=m + float(late.mean()),
        negative_bookings=signs,
        terminal_clicks=int(terminal.sum()),
        predicted_click=expected,
        first_history=log[:100],
    )


def experiment(e, rng, literal=False, drive=(0.5, 0.5), reference=None):
    p, q = e["source_port"], e["receiver_port"]
    h = hand(p, e["sector"])
    gs = gains(p, q, e["forward"], e["sector"], e["two_step"])
    pa, pb = (0.5, 0.5) if e["matched"] else (e["p_source"], e["p_receiver"])
    left = reference if reference is not None else h
    local_drive = (0.5, 0.5) if reference is None else tuple(e["local_drive"])
    local = collection(left, pa, gs, False, rng, *local_drive)
    distant = collection(h, pb, gs, True, rng, *drive)
    a, b = rates(local), rates(distant)
    ratio = contrasts(a, b)
    if reference is None:
        s, Q, wa, wb, va, vb = map(float, compare(h["gamma"], h["lam"], pa, pb))
    else:

        def rates_at(h0, pr, ds):
            fr = 1 / (1 + ds[0] / pr * (1 - np.exp(1j * h0["gamma"])))
            return np.angle(fr), np.log1p(ds[1] / pr * (1 - h0["lam"])), abs(fr)

        wa, ka, va = rates_at(left, pa, local_drive)
        wb, kb, vb = rates_at(h, pb, drive)
        s, Q = wa / wb - 1, ka / kb * wb / wa
    if ratio["visible"]:
        assert ratio["s_99"][0] <= s <= ratio["s_99"][1]
        assert ratio["Q_99"][0] <= Q <= ratio["Q_99"][1]
    control = {}
    if literal:
        for mode in ("line", "duration"):
            control[mode] = raw_trials(h, pb, gs[0], mode, 2, 0, rng)
    return dict(
        setup=e,
        local=local,
        terminal=distant,
        local_rates=a,
        distant_rates=b,
        counts_inference=ratio,
        predicted=dict(
            s=s,
            Q=Q,
            source_rad=wa,
            receiver_rad=wb,
            local_visibility_after_a_period=va ** (2 * np.pi / wa),
            distant_visibility_after_a_period=vb ** (2 * np.pi / wb),
        ),
        direct_trials=control,
    )


def controls():
    h = hand(0, 0)
    r = h["rotations"][0]
    u = h["axis"]
    v = h["rotating"]
    levels = [projector(u), projector(v)]
    survival = []
    for level in levels:
        post = r @ level @ r.T
        survival.append(float(np.trace(level @ post).real))
    assert np.allclose(survival, [1, 1])
    off = prepare(h, "line_off", 1)
    peak_loss = float(np.max(abs(r @ off @ r.T - off)))
    assert peak_loss < 2e-14
    # A single fixed rotation preserves the full spin norm of the duration hand;
    # the randomized source produces the separately measured exponential.
    fixed = np.linalg.matrix_power(r, 16) @ h["v"]
    return dict(
        sharp_level_repeat=survival,
        line_off_signal_change=peak_loss,
        fixed_seam_spin_length_at_16=float(np.linalg.norm(fixed)),
        randomized_spin_length_at_16=h["lam"] ** 16,
    )


def source_banks(rng):
    measurements = []
    for sector in (0, 1):
        h = hand(0, sector)
        rows = collection(h, None, np.ones((2, 1)), False, rng)
        fitted = rates(rows)
        assert fitted["omega_99"][0] <= h["gamma"] <= fitted["omega_99"][1]
        assert fitted["decay_99"][0] <= -math.log(h["lam"]) <= fitted["decay_99"][1]
        measurements.append(dict(sector=sector, rows=rows, reading=fitted))
    return measurements


def run():
    j = json.loads((HERE / "native-predictions.json").read_text())
    rng = np.random.default_rng(SEED)
    all_panels = {}
    for pop in j["populations"]:
        for key, e in pop["selected_experiments"].items():
            name = f"L{e['level']}_{key}"
            raw = (
                e["level"] == 0 and key in ("0_matched_clock", "0_red", "0_two_step")
            ) or (e["level"] == 2 and key == "1_near_one")
            all_panels[name] = experiment(e, rng, raw)
    return dict(
        seed=SEED,
        detector_bank=BANK,
        individual_absolute_error_simultaneous_99=EPS,
        maximum_banks=10000,
        prediction_file_sha256=digest(HERE / "native-predictions.json"),
        acquisition_design_sha256=digest(HERE / "FOLLOWUP.md"),
        controls=controls(),
        source_active_tick_banks=source_banks(rng),
        panels=all_panels,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    opt = cli.parse_args()
    record("detector-records.json", run(), opt.write)
    print(
        "Verified the local and remote spectra and lifetimes from independent detector counts."
    )
