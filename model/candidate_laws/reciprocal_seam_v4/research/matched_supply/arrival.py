"""A middle home clock predicts when to catch a charge and what each switch will cost."""

from math import log, sqrt

import numpy as np

from ..native_pairs import frequency
from . import closed_plan, local_work
from .closed import Closed

FIELDS = (0, -1, 1)
TRIALS = 16_000_000
SEED = 1151
LIMIT = 1024
REQUIRED = .99
TEST_SEED = 1153
WORK_TRIALS = 64_000_000


def launch(f, screened, **kw):
    c = Closed(f, f, mask=63 if screened else 0, **kw)
    if not screened:
        arms, ledger = local_work.prepare(c, (f, f), spread=False)
        return c, arms, ledger
    # When all tip costs are paid the low line is the equal two-seat input.
    b = c.book
    x, y = np.zeros((2, len(b.words)))
    x[b.labels[b.blank]] = 1.
    for i in (4, 5):
        for j in (6, 7):
            y[b.labels[b.blank-(3 << 6)+(1 << i)+(1 << j)]] = .5
    return c, (x, y), dict(accepted=1., refused=0.)


def clocks():
    rng = np.random.default_rng(SEED)
    g, neutral = closed_plan.gain(rng)
    count = len(FIELDS)*2*2*2*len(frequency.TIMES)
    error = 2*sqrt(log(2*count/.01)/(2*TRIALS))+1e-5
    rows = []
    for f in FIELDS:
        for screened in (False, True):
            c, arms, ledger = launch(f, screened)
            banks = []
            for j, x in enumerate(arms):
                y = c.evolve(x, j, frequency.TIMES)
                banks.append(abs(y)**2 @ c.book.occupied[:, [2, 8]])
            k = rng.binomial(TRIALS, np.clip(banks, 0., 1.))
            for side, sign in enumerate((-1, 1)):
                diff = sign*(k[1, :, side]-k[0, :, side])/TRIALS
                reading = frequency.half_angle(diff, error)
                rows.append(dict(field=f, paid=screened, side=side, price=reading,
                                 hits=k[:, :, side].tolist(), source=ledger))
    return dict(times=frequency.TIMES, count=count, trials=TRIALS, seed=SEED, error=error,
                neutral=neutral, calibration=[sqrt(2)*x for x in g], rows=rows)


def infer(e, k):
    if e[0] <= k[1]:
        raise ValueError("The charged and paid frequencies overlap")
    return sqrt(e[0]**2-k[1]**2), sqrt(e[1]**2-k[0]**2)


def predict(e, k):
    """The middle receiver supplies two intervals. No terminal or pair data enter."""
    m = infer(e, k)
    a, b = sum(m)/2, sum(k)/2
    t = np.arange(1, LIMIT+1)
    w = np.hypot(a, b)
    uniform = np.exp(-1j*t*a)
    odd = np.cos(t*w)-1j*a/w*np.sin(t*w)
    near = abs(uniform+odd)**2/4
    far = abs(uniform-odd)**2/4
    middle = (b/w*np.sin(t*w))**2/2
    allowance = t*(m[1]-m[0]+k[1]-k[0])+1e-7
    lower = far-allowance
    meets = np.flatnonzero(lower >= REQUIRED)
    stop = int(meets[0] if len(meets) else lower.argmax())
    rows = []
    for i in (0, stop):
        work = a*np.array([near[i], -middle[i], far[i], 2*middle[i]])
        eps = 2*((m[1]-m[0])/2+a*allowance[i])
        rows.append(dict(tick=i+1, occupancy=[near[i], middle[i], far[i]],
                         tolerance=allowance[i], work=work.tolist(), radius=eps))
    return dict(price=m, reached=bool(len(meets)), best_upper=float(max(far+allowance)),
                checks=rows)


def forecast(data):
    rows = []
    for i, charged in enumerate(data["rows"]):
        if charged["paid"]:
            continue
        control = data["rows"][i+2]
        if (not control["paid"] or charged["field"] != control["field"]
                or charged["side"] != control["side"]):
            raise ValueError("Unmatched clock banks")
        k = control["price"]
        a, b = data["calibration"]
        if a > k[1] or b < k[0]:
            raise ValueError("Paid and neutral scales disagree")
        rows.append(dict(field=charged["field"], side=charged["side"],
                         **predict(charged["price"], k)))
    return rows
