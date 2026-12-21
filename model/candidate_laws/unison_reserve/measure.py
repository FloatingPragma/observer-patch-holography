"""Audit only received packets. The class implementing the energy account is absent."""

import math
import numpy as np
from ..chime import sphere
from ..unison import observer
from ..unison_weave.continuity import endpoints
from .law import require


def read(sample, limit, payment, prepared):
    n = len(sample[0]["faces"])
    receivers = (0, n - 1, 2, 4) if prepared else (0, n - 1)
    deliveries = [observer.delivered(*sample, who, corner_bundle=True) for who in receivers]
    log, tape, _, receipt = deliveries[0]
    require(
        all(one[-1]["active_sha256"] == receipt["active_sha256"] for one in deliveries), "delivery"
    )
    T = log["passes"]
    require(log["strict_repairs"] <= limit and 0 < payment, "supply")
    stock = np.asarray(log["initial_loads"])
    codes = sphere._codes(log).reshape(n, T, 3).astype(int)
    peers = log["partners"]
    slots, side = endpoints(log)
    cap = math.ceil(limit / 3)
    current = np.zeros(3 * n // 2, int)
    seen = np.zeros((n, 3), int)
    turns = np.zeros(n, int)
    events = affected = blocked = fresh = 0
    score = no_wave = 0.0
    charge = int(np.count_nonzero(stock - 1))
    noise = []
    output = dict(receipts=[x[-1] for x in deliveries], changes=log["strict_repairs"], writes=T)
    for t in range(T):
        sent = np.zeros_like(seen)
        before = codes[:, t] // 27
        after = codes[:, t] // 3 % 3
        # The two signed records suffice to integrate the central reading.
        step = after - before
        require(np.array_equal(stock, before[:, 0]), "home continuity")
        stock = after[:, -1]
        turns += step.sum(axis=1)
        for i, k in zip(*np.where(side == 1), strict=True):
            j = peers[i][k]
            m = peers[j].index(i)
            edge = slots[i, k]
            x = int(current[edge])
            dx = int(step[i, k])
            delta = int(before[j, m] - before[i, k])
            strict = abs(delta) == 2
            fresh += int(strict)
            if abs(delta) == 1:
                possible = abs(x + delta) <= cap or abs(x + delta) < abs(x)
                require(not dx or possible, "forbidden current")
                blocked += int(not possible)
                if not prepared:
                    events += 1
                    incoming = int(seen[i, k] + seen[j, m])
                    affected += int(incoming > 0 and possible)

                    def log_probability(wave):
                        old = 2 * max(0, cap**2 - x * x) + wave + 1
                        new = old - 2 * (2 * x * delta + 1) if possible else 0
                        return math.log((new if dx else old) / (old + new))

                    ll = log_probability(incoming)
                    score += ll + math.log(2)
                    no_wave += ll - log_probability(0)
            # Derive the available outgoing count by subtracting the change
            # in total immobile cost, independently of any stored bank.
            current[edge] += dx
            due = max((x + dx) ** 2, cap**2) - max(x * x, cap**2)
            signal = int(strict) * payment - due
            require(signal >= 0, "insufficient supply")
            for home, port in ((i, k), (j, m)):
                other = peers[home][(port + 1) % 3]
                other_port = peers[other].index(home)
                sent[other, other_port] = seen[home, port] + signal
        seen = sent
        require(np.array_equal((side * current[slots]).sum(1), turns), "Gauss")
        reserve = int(np.maximum(0, current**2 - cap**2).sum())
        require(
            int(seen.sum()) + 2 * reserve == payment * (charge - int(np.count_nonzero(stock - 1))),
            "work",
        )
        require(np.all((0 <= tape["lab"][t]) & (tape["lab"][t] <= seen)), "count support")
        noise.extend(tape["close"][t] - current)
    require(fresh == log["strict_repairs"], "strict count")
    clicks = tape["lab"]
    output.update(
        odd=events,
        blocked=blocked,
        exposed=affected,
        gain_fair=score,
        gain_no_wave=no_wave,
        clicks=int(clicks.sum()),
        excess=reserve if T else 0,
        field_samples=len(noise),
        field_ss=float(np.dot(noise, noise)),
    )
    if prepared:
        edge = slots[0, peers[0].index(1)]
        require((stock == 1).all() and fresh == 1 and T >= 2, "wrong final loads")
        require(codes[0, -1, 0] == 58 and peers[0][0] == 1, "wrong encounter")
        require(np.count_nonzero(np.delete(seen, [2, 4], axis=0)) == 0, "wrong stations")
        require(not clicks[:-1].any(), "early count")
        output.update(
            final=float(tape["close"][-1, edge]),
            response=[int(clicks[-1, h].sum()) for h in (2, 4)],
            endpoint=int(current[edge]),
        )
    return output
