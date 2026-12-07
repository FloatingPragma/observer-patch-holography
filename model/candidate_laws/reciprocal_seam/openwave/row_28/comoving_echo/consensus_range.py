"""Compare identical agreed bit histories against independently clocked control echoes."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "consensus-range.json"
# Record positive elapsed proper times as log of a rational in a fixed clock
# unit. The same unit is supplied in all three controls, including Minkowski.
LAUNCH = (Q(1), Q(4, 3), Q(16, 9))
CHI = Q(1, 16)
STATIC_RADIUS = Q(1, 15)
WORDS = list(product((0, 1), repeat=3))


def free_events(start):
    # A and B are freely comoving in flat de Sitter, a(t)=exp(t). The
    # conformal-coordinate cost of each identified one-way leg is chi.
    emission = 1 / start
    arrival = emission - CHI
    returned = arrival - CHI
    acknowledged = returned - CHI
    assert min(arrival, returned, acknowledged) > 0
    return [start, 1 / arrival, 1 / returned, 1 / acknowledged]


def stationary_events(start):
    # Fixed radius in static de Sitter. One-way central-clock time is
    # atanh(R), so the exponentiated round trip is rational. The mirror's
    # own rate is sqrt(1-R²). Keep its stamps in an exact log/surd encoding.
    delay = (1 + STATIC_RADIUS) / (1 - STATIC_RADIUS)
    # A flat inertial reflector at distance (log delay)/2 gives the same A stamps.
    return start * delay


def clock_records(arm):
    records = []
    ref = Q(1)
    # Each station may choose its own proper-time origin. B's first reception
    # is its local zero. No synchronization is used in the range calculation.
    for i, start in enumerate(LAUNCH):
        if arm == "free_de_sitter":
            emit, b_read, a_read, b_ack = free_events(start)
            if i == 0:
                ref = b_read
            # Independent proper-radius calculation: at reflection the two
            # null legs satisfy e^(tB-tA)-1 = 1-e^(tB-tReturn).
            radius = CHI * b_read
            assert b_read / emit - 1 == radius == 1 - b_read / a_read
            b_since_first = b_read / ref
            b_ack_since_first = b_ack / ref
            rate_squared = Q(1)
        else:
            a_read = stationary_events(start)
            emit = start
            # A sends its acknowledgement upon return. B times that local
            # receipt; propagation has the same constant one-leg duration.
            b_since_first = start
            b_ack_since_first = a_read
            rate_squared = 1 - STATIC_RADIUS**2 if arm == "held_de_sitter" else Q(1)
        records.append(
            dict(
                tag=i,
                A_emit_exp=str(emit),
                A_first_return_exp=str(a_read),
                A_round_trip_exp=str(a_read / emit),
                B_reception_log_argument=str(b_since_first),
                B_ack_log_argument=str(b_ack_since_first),
                B_local_log_multiplier_squared=str(rate_squared),
            )
        )
    return records


def exchange(sequence, item, *, flip=False, drop_ack=False):
    # The ideal channel preserves bits. A issues the final confirmation only
    # when its stored transmission matches both fields of B's return.
    sent = (sequence, item)
    label, value = item
    b_observation = (sequence, (label, value ^ int(flip)))
    returned = b_observation
    a_agreed = sent[1] if returned == sent else None
    confirmation = (
        (sequence, a_agreed) if a_agreed is not None and not drop_ack else None
    )
    b_agreed = b_observation[1] if confirmation == b_observation else None
    return a_agreed, b_agreed


def acknowledge(records, repeated):
    # Enumerate each possible independently chosen input once. The echo
    # carries (tag,payload). The final A->B leg acknowledges that exact pair.
    # B stores the agreed pair only after that acknowledgment; arrival order
    # of A and B's events is never compared using a common timestamp.
    prefixes = [set() for _ in records]
    for word in WORDS:
        a_agreed, b_agreed = [], []
        for rec in records:
            i = rec["tag"]
            item = (0, word[0]) if repeated else (i, word[i])
            at_a, at_b = exchange(i, item)
            assert at_a == at_b == item
            assert Q(rec["A_first_return_exp"]) > Q(rec["A_emit_exp"])
            assert Q(rec["B_ack_log_argument"]) > Q(rec["B_reception_log_argument"])
            a_agreed.append(at_a)
            b_agreed.append(at_b)
            assert a_agreed == b_agreed
            prefixes[i].add(tuple(b_agreed))
    cardinalities = [len(p) for p in prefixes]
    assert cardinalities == ([2, 2, 2] if repeated else [2, 4, 8])
    return dict(
        acknowledged_transmissions=[1, 2, 3],
        distinct_prefix_words=cardinalities,
        independent_bits=[n.bit_length() - 1 for n in cardinalities],
    )


def envelope(marks, uncertainty):
    # Independent proper timestamp errors bounded by uncertainty, in the
    # logarithmic coordinate: every exp(time) lies in [value/g,g*value].
    # Each second difference of three round-trip times uses six stamps and
    # absolute coefficients 1+1+2+2+1+1=8.
    curvature = marks[2] * marks[0] / marks[1] ** 2
    return [curvature / uncertainty**8, curvature * uncertainty**8]


def readout():
    assert exchange(2, (2, 1), flip=True) == (None, None)
    assert exchange(2, (2, 1), drop_ack=True) == ((2, 1), None)
    runs = {}
    count = None
    for arm in ("free_de_sitter", "held_de_sitter", "flat_at_rest"):
        clocks = clock_records(arm)
        independent = acknowledge(clocks, False)
        copies = acknowledge(clocks, True)
        if count is None:
            count = independent
        assert independent == count
        d = [Q(c["A_round_trip_exp"]) for c in clocks]
        curvature = d[2] * d[0] / d[1] ** 2
        band = envelope(d, Q(10001, 10000))
        runs[arm] = dict(
            clock_records=clocks,
            independently_acknowledged=independent,
            repeated_source_bit_control=copies,
            exponentiated_range_curvature=str(curvature),
            curvature_bounds=list(map(str, band)),
        )
    free, held, flat = [
        runs[k] for k in ("free_de_sitter", "held_de_sitter", "flat_at_rest")
    ]
    free_d = [Q(c["A_round_trip_exp"]) for c in free["clock_records"]]
    held_d = [Q(c["A_round_trip_exp"]) for c in held["clock_records"]]
    assert free_d == [Q(8, 7), Q(6, 5), Q(9, 7)] and held_d == [free_d[0]] * 3
    assert [c["A_first_return_exp"] for c in held["clock_records"]] == [
        c["A_first_return_exp"] for c in flat["clock_records"]
    ]
    assert Q(free["curvature_bounds"][0]) > Q(held["curvature_bounds"][1]) >= 1
    # On an inertially receding flat worldline returns are affine in A time.
    # At equispaced emissions any first two round-trip delays predict the third.
    forecast = free_d[1] ** 2 / free_d[0]
    assert forecast == Q(63, 50) and free_d[2] / forecast == Q(50, 49)
    native_inputs = [
        HERE / "results.json",
        HERE.parent / "volume_readout/small_sphere_diamonds/diamonds.json",
        HERE.parent / "field_continuation/continuation.json",
    ]
    return dict(
        scope="Analytic control geometries with ideal light, local proper clocks, prompt replies and identified worldlines.",
        clock_unit="Same independent proper-time unit in all controls; exp stamps encode logarithms exactly.",
        de_sitter_rate_in_clock_units=1,
        free_comoving_coordinate=str(CHI),
        held_static_areal_radius=str(STATIC_RADIUS),
        max_log_stamp_error="log(10001/10000)",
        corrupted_third_payload="A and B both withhold agreement",
        lost_third_ack="A saw the matching return; B lacks confirmation from A",
        stationary_flat_distance="log(8/7)/2",
        matched_flat_inertial_third_round_trip_exp=str(forecast),
        free_over_matched_flat_third=str(free_d[2] / forecast),
        runs=runs,
        native_evidence_sha256={
            p.relative_to(HERE.parent).as_posix(): sha256(p.read_bytes()).hexdigest()
            for p in native_inputs
        },
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable the exact event and codeword checks.")
    data = json.dumps(readout(), indent=2) + "\n"
    if args.write:
        OUT.write_text(data)
    elif OUT.read_text() != data:
        raise SystemExit("Consensus and free-range control readings changed.")
    print(
        "Verified three acknowledged independent bits, duplicate controls, free/held clock records and the held-out free-motion discriminant."
    )
