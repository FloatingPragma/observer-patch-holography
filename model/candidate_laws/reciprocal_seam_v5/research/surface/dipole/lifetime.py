"""Stop on the first change in the number of transfers across an exposed gateway."""

import numpy as np

from .... import dynamics as law
from .clock import N
from .guide import RADIUS, TRIALS
from .pair import ORIGINS, STOPS, bridge
from .return_path import LENGTH, table

OFFERS = (1, 2, 4, 8, 16)


def hazard():
    """On a retained one-pair branch the gateway flux is +3 from a blank start."""
    lose = np.zeros((N, N))
    gain = np.zeros_like(lose)
    for i, j in np.ndindex(lose.shape):
        a = 0 if i == ORIGINS[0] else 5
        b = 5 if j == ORIGINS[1] else 0
        raw = law.primary((a, b), [(0, 1)], (3,))
        for ((x, y), (field,)), p in law.distribution(raw).items():
            if field == 0:
                if (x, y) != (5, 0):
                    raise ArithmeticError("Invalid return")
                lose[i, j] += p
            elif field == 6:
                if (x, y) != (0, 5):
                    raise ArithmeticError("Invalid second transfer")
                gain[i, j] += p
            elif field != 3 or (x, y) != (a, b):
                raise ArithmeticError("Invalid hold")
    return lose, gain


def checked(arms, stream):
    frequencies = np.random.default_rng([2026120113, 71, *stream]).multinomial(
        TRIALS, arms/arms.sum())/TRIALS
    if np.max(abs(frequencies-arms)) > RADIUS:
        raise ArithmeticError("Disposition rates")
    return frequencies.tolist()


def first(t):
    p = table(t)[0, 0]
    lose, gain = p*p/2, (1-p)**2/2
    rates = np.array([lose, gain, 1-lose-gain])
    k = table(t)
    arrivals = np.outer(k[ORIGINS[0]], k[ORIGINS[1]])
    if np.max(abs(np.array([(arrivals*x).sum() for x in hazard()])-rates[:2])) > 2e-12:
        raise ArithmeticError("First disposition")
    return dict(stop=t, rates=rates.tolist(), observed=checked(rates, [0, t]),
                bridge_change=float(-.5*lose+1.5*gain))


def repeated(t):
    """Compare the 144 positions with the independent four-shell recurrence."""
    k = table(t)
    lose, gain = hazard()
    exposure = k @ (lose+gain) @ k.T
    minimum = float(exposure.min())
    if minimum <= 0:
        raise ArithmeticError("No uniform limit on survival")
    one = np.zeros((N, N))
    one[ORIGINS] = 1.
    shell = np.eye(4)[LENGTH[0]]
    kernel = (shell.T @ k @ shell)/shell.sum(axis=0)[:, None]
    if np.max(abs(k @ shell-shell @ kernel)) > 2e-12:
        raise ArithmeticError("Shell clock mismatch")
    occupied = np.arange(4) == 0
    hold = 1-.5*np.equal.outer(occupied, occupied)
    step = np.kron(kernel, kernel)*hold.ravel()
    expected = float(np.linalg.solve(np.eye(16)-step, np.ones(16))[0])
    lost = added = 0.
    records = []
    for count in range(1, max(OFFERS)+1):
        before = one.sum()
        one = k.T @ one @ k
        lost += (one*lose).sum()
        added += (one*gain).sum()
        one *= 1-lose-gain
        survival = one.sum()
        radial = np.linalg.matrix_power(step, count)[0].sum()
        if (abs(radial-survival) > 2e-11 or abs(survival+lost+added-1) > 2e-11
                or survival > (1-minimum)*before+2e-11):
            raise ArithmeticError("Survival transfers")
        if count in OFFERS:
            rates = np.array([lost, added, survival])
            records.append((count, rates.tolist(), checked(rates, [count, t])))
    return dict(stop=t, min_exit=minimum, mean=expected, records=records)


def contrast(t):
    """Keep every subsequent transfer. Only the present occupation is queried."""
    i, j = ORIGINS[0], N+ORIGINS[1]
    exchange = np.eye(2*N)
    exchange[[i, j]] = (exchange[i]+exchange[j])/2
    k = np.kron(np.eye(2), table(t))
    move = k @ exchange
    initial = np.r_[np.ones(N), np.zeros(N)]
    x, y = initial.copy(), initial.copy()
    x[i], x[j] = 0., 1.
    out = []
    for r in range(1, max(OFFERS)+1):
        x, y = x @ move, y @ move
        if abs(x.sum()-N)+abs(y.sum()-N) > 2e-10:
            raise ArithmeticError("Lost material")
        # A symmetric difference before the offer changes the mean right count
        # by half the difference of the two gateway occupations.
        if r in OFFERS:
            out.append((r, float(x[N:].sum()), float(y[N:].sum())))
    if not np.all(np.linalg.matrix_power(move, 2) > 0):
        raise ArithmeticError("Some mean occupations cannot communicate")
    return out


if __name__ == "__main__":
    bridge()
    for stop in STOPS:
        print(first(stop))
    for spacing in (24, 48):
        print(repeated(spacing))
        print(contrast(spacing))
