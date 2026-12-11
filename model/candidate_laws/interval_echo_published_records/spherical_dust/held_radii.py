"""Hold out three exterior releases after calibrating on an ordinary clock pair."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as Q

from model.candidate_laws.interval_echo import clock
from model.candidate_laws.interval_echo_partition_repair.published_strings import archive
from model.executable_model import federation
from model.experiments.interval_echo_clock.publication import SCHEDULE

from .body import Body, gravitational_mass
from . import exterior_reader as meter


def clock_gain(body):
    data = body.exterior_records()
    e0, e1 = data["emitted"]
    t0, t1 = data["received"]
    emitted, received = e1 - e0, t1 - t0
    # Each difference of two integer clock readings has at most one tick
    # of rounding error. The inferred mass decreases with the frequency ratio.
    def gain(z):
        return (1 - z*z) / (2 * (Q(1, 2) - z*z/4)) / body.ordinary
    return (gain(Q(emitted + 1, received - 1)),
            gain(Q(emitted - 1, received + 1)))


def panel(body, radius, gain):
    tick = Q(1, 2**38)
    mu = gravitational_mass(body.gravitating_count)
    floor = Q(radius, 2)
    rows = []
    for dt in (Q(1, 8), Q(1, 16)):
        with localcontext() as ctx:
            ctx.prec = 48
            age = Decimal(dt.numerator) / dt.denominator
            position = body.radius_after_release(Decimal(radius), age)
            ticks = int((position * (2**38)).to_integral_value())
        for mass in (1, 3):
            independent, _, _ = meter.released(mu, mass, float(dt), 32, radius=radius)
            if abs(independent - float(ticks * tick)) > float(tick):
                raise ValueError("Hamiltonian clock and independent areal-radius counter disagree")
        acceleration = 2 * (ticks * tick - radius) / dt**2
        # The probe starts at rest. Until it reaches floor, |r''| <= A.
        # Its maximum excursion on this appointment keeps it above floor.
        A = mu / floor**2
        if A * dt**2 / 2 >= radius - floor:
            raise ValueError("Release left the certified exterior strip")
        # Differentiating r'' = -mu/r² twice bounds |r''''| on this strip.
        fourth = 2 * mu * (A / floor**3 + 3 * (A*dt)**2 / floor**4)
        error = tick / dt**2 + fourth * dt**2 / 12
        lower = -gain[1] * body.gravitating_count / radius**2
        upper = -gain[0] * body.gravitating_count / radius**2
        if not (acceleration - error <= lower <= upper <= acceleration + error):
            raise ValueError("The ordinary-clock forecast missed the held release")
        rows.append(dict(proper_time=str(dt), radius_ticks=ticks,
                         acceleration=str(acceleration), error_bound=str(error)))
    acceleration = (4*Q(rows[1]["acceleration"]) - Q(rows[0]["acceleration"])) / 3
    return dict(radius=radius, records=rows, extrapolated_acceleration=str(acceleration))


def recovery_release(words, gain):
    """Predict the added pull from a frozen decoder's errors at fixed single rates."""
    observations = {}
    for name, weights in archive.address_lotteries(words).items():
        if name == "blank":
            continue
        counts = Counter()
        for word, w in zip(words, weights, strict=True):
            counts[word] += w
        observations[name] = counts
    ordinary, held = (observations[name] for name in ("ordinary", "held"))
    decoder = {h: int(ordinary[1, h] > ordinary[0, h]) for h in (0, 1)}
    if decoder != {0: 1, 1: 0}:
        raise ValueError("The ordinary comparison no longer selects the anti-correlated decoder")
    def readings(counts):
        return (counts[1, 0]+counts[1, 1], counts[0, 1]+counts[1, 1],
                sum(p for (t, h), p in counts.items() if t != decoder[h]))
    traveller, home, e0 = readings(ordinary)
    t1, h1, e1 = readings(held)
    if (traveller, home) != (t1, h1):
        raise ValueError("The two single-clock rates must agree")
    extra = (e1 - e0) / 2
    if extra != held[1, 1]-ordinary[1, 1]:
        raise ValueError("Recovery forecast missed independent same-service source count")
    tests = []
    for r in (3, 6, 12):
        initial, final = [panel(Body(traveller, data[1, 1]), r, gain) for data in (ordinary, held)]
        lower, upper = -gain[1]*extra/r**2, -gain[0]*extra/r**2
        for a, b in zip(initial["records"], final["records"], strict=True):
            reading = Q(b["acceleration"]) - Q(a["acceleration"])
            error = Q(b["error_bound"]) + Q(a["error_bound"])
            if not (reading-error <= lower <= upper <= reading+error):
                raise ValueError("Error-based forecast missed the differential range counter")
        tests.append(dict(radius=r, predicted_acceleration_bounds=list(map(str, (lower, upper))),
                          extrapolated_difference=str(Q(final["extrapolated_acceleration"]) -
                                                      Q(initial["extrapolated_acceleration"]))))
    return dict(posted_counts=[words.count(p) for p in archive.PAIRS], single_rates=[str(traveller), str(home)],
                ordinary_error=str(e0), held_error=str(e1), predicted_extra_mass=str(extra), releases=tests)


def run():
    counts = meter.source_counts()
    ordinary = Body(*counts["ordinary"])
    gain = clock_gain(ordinary)
    if not gain[0] <= gravitational_mass(1) <= gain[1]:
        raise ValueError("Ordinary clock calibration missed the specified coupling")
    rows = {name: [panel(Body(*source), r, gain) for r in (3, 6, 12)]
            for name, source in counts.items()}
    held = Q(rows["held"][0]["extrapolated_acceleration"])
    baseline = Q(rows["ordinary"][0]["extrapolated_acceleration"])
    seeds = {}
    car = federation(1)
    for seed in (31, 2026112607):
        trial = clock.material_replay(car, SCHEDULE, age_bits=3, seed=seed, analyzer=0)
        setting = sum(x["tick"] for x in trial["local_events"][:5]) % 2
        journey = clock.material_replay(car, SCHEDULE, age_bits=3, seed=seed, analyzer=setting)
        words = tuple((x["tick"], x["home_tick"]) for x in journey["local_events"])
        if seed == 31 and words != archive.posted_words():
            raise ValueError("The source clock failed to reproduce its published journey")
        seeds[str(seed)] = recovery_release(words, gain)
    return dict(
        source_counts={k: list(map(str, v)) for k,v in counts.items()},
        ordinary_clock_gain_bounds=list(map(str, gain)), supplied_gain=str(gravitational_mass(1)),
        radius_tick="1/274877906944", panels=rows,
        measured_held_to_ordinary_at_three=str(held / baseline), recovery_to_release=seeds,
        held_to_ordinary_source=str(sum(counts["held"]) / sum(counts["ordinary"])),
    )
