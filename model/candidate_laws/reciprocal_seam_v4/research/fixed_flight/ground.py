"""Fill the negative lines by a fixed ramp. Donate before an impulse on every A."""

from math import pi

import numpy as np
from scipy.linalg import expm
from scipy.special import betainc

from ...dynamics import RATE
from ..active_recoil import meters
from . import circuit, plan, reader, training

STEPS = 1024
SEED = 1607


def filled(h, steps=STEPS):
    """Factor only the computation. Every occupied column gets the same ramp."""
    e, v = np.linalg.eigh(h[:24, :24].toarray())
    d = RATE*(1-np.exp(2j*pi*np.fft.fftfreq(plan.SIZE)))[:, None]
    a = np.zeros((plan.SIZE, 24), complex)
    b = np.ones_like(a)
    old = work = 0.
    for s in betainc(9, 5, np.arange(1, steps+1)/steps):
        work += (s-old)*2*np.vdot(b, d*a).real
        freq = np.hypot(e, s*abs(d))
        c = np.cos(freq)
        t = -1j*np.sin(freq)/freq
        a, b = c*a+t*(e*a+s*d.conj()*b), c*b+t*(s*d*a-e*b)
        old = s
    # Positive projection error, including the lowest doublet and the opposite extreme.
    pa = (a+(e*a+d.conj()*b)/freq)/2
    pb = (b+(d*a-e*b)/freq)/2
    leak = float(np.linalg.norm([pa, pb]))
    columns = np.concatenate((v*a[:, None, :], (meters.Z @ v)*b[:, None, :]), axis=1)
    if np.max(abs(abs(a)**2+abs(b)**2-1)) > 1e-10:
        raise ValueError("Invalid ramp normalization")
    return columns, dict(steps=steps, switch=float(work), leak=leak, floor=-float(freq.sum()),
                         minimum=float(freq.min()), next=float(np.sort(freq.ravel())[2]))


def energies(h, columns):
    """Apply the real-space generator to all 384 occupied columns independently."""
    n = plan.SIZE
    phase = np.fft.ifft(np.eye(n))*np.sqrt(n)
    x = np.einsum("ij,jkl->ikjl", phase, columns).reshape(48*n, 24*n)
    initial = float(np.vdot(x, h @ x).real)
    # A nonzero phase ramp shifts A out of alignment with B.
    x.reshape(n, 48, -1)[:, :24] *= np.exp(
        2j*pi*plan.TRAIN_MODE*np.arange(n)/n)[:, None, None]
    return initial, float(np.vdot(x, h @ x).real)-initial


def run():
    rows = []
    step = circuit.tag_step()
    for side, y, _ in training.source():
        h = circuit.route(side)
        guide = circuit.Release(h)
        columns, ramp = filled(h)
        quick = filled(h, 16)[1]
        # Uniform donor carries the same active contact as the receiver.
        m = h[:24, :24].toarray()
        donation = expm(-2j*m) @ (-1j*y)
        after = guide.waves[2] @ columns
        energy, switch = energies(h, after)
        if abs(energy+plan.SIZE*np.trace(m).real-ramp["switch"]) > 1e-8:
            raise ValueError("The charged ramp does not balance")
        if np.linalg.norm(after[0, :24]) > 1e-10:
            raise ValueError("Uniform A is occupied")
        rng = np.random.default_rng(SEED+side)
        tag = circuit.tag_calibration(step, rng)
        data = []
        for mode, stops in [(plan.TRAIN_MODE, [plan.TRAIN_STOP]),
                            *((k, plan.STOPS) for k in plan.MODES)]:
            _, clicks = circuit.launch(mode, rng)
            q = reader.pitch(clicks)
            j = round(plan.SIZE*q/(2*pi)) % plan.SIZE
            # At the selected mode the A input comes only from mode zero.
            # The B input stays in place. Its partners in other modes are untouched.
            if not j:
                raise ValueError("Impulse requires a resolved nonzero mode")
            for t in stops:
                u = guide.waves[t, j]
                blank = u[:, 24:] @ after[j, 24:]
                added = u[:, :24] @ donation
                p = [circuit.coincidence(x, 0.) for x in
                     (blank, np.column_stack((blank, added)))]
                hits = rng.binomial(plan.TRIALS, p).tolist()
                if mode == plan.TRAIN_MODE:
                    fit = reader.infer(tag, clicks, hits)
                    training_record = dict(launch=clicks, terminal=hits, fit=fit)
                else:
                    prediction = reader.predict(fit, clicks, t)
                    data.append(dict(mode=mode, t=t, launch=clicks, terminal=hits,
                                     chord=prediction, excess=reader.excess(hits).tolist()))
        rows.append(dict(side=side, ramp=ramp, quick=quick, energy=energy, kick=switch,
                         tag=tag, training=training_record, waves=data))
    return dict(seed=SEED, rows=rows)
