"""Independent, read-only dyadic-tensor replay of all recorded observer outcomes."""

import gzip
import json
import math
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
IND = range(3)
CARTESIAN = [[float(i == k) for k in IND] for i in IND]
N = 1048576
BOUND_TESTS = 32768
LOG = math.log(2 * BOUND_TESTS / 0.01)
A = (1 + math.sqrt(3 / 8)) / 2
B = 1 - A


def check(flag, message):
    if not flag:
        raise ValueError(message)


def near(a, b, where):
    check(abs(a - b) < 5e-10, where)


def tab(f):
    return [[f(i, j) for j in IND] for i in IND]


def inner(x, y):
    return sum(x[i][j].conjugate() * y[i][j] for i in IND for j in IND)


def project(m):
    tr = sum(m[i][i] for i in IND) / 3
    return tab(lambda i, j: (m[i][j] - m[j][i]) / 2 + CARTESIAN[i][j] * tr)


def rotation(v, theta):
    c, s = math.cos(theta), math.sin(theta)

    # Active right-handed Rodrigues rotation in the oriented Cartesian frame.
    def entry(i, j):
        axial = 0 if i == j else v[3 - i - j] * (1 if (i - j) % 3 == 1 else -1)
        return c * CARTESIAN[i][j] + (1 - c) * v[i] * v[j] + s * axial

    return tab(entry)


def pulse(m, axis, angle, steps, left, right, use_filter):
    u, v = (rotation(axis, angle * g / steps) for g in (left, right))
    for _ in range(steps):
        a = tab(lambda i, j: sum(u[i][k] * m[k][j] for k in IND))
        m = tab(lambda i, j: sum(a[i][k] * v[j][k] for k in IND))
        if use_filter:
            m = project(m)
    return m


def source():
    golden = (1 + math.sqrt(5)) / 2
    z = [0, 1 / math.sqrt(1 + golden**2), golden / math.sqrt(1 + golden**2)]
    x, y = CARTESIAN[0], [0, z[2], -z[1]]
    plus = [(a + 1j * b) / math.sqrt(2) for a, b in zip(x, y)]
    modes = [plus, z, [v.conjugate() for v in plus]]
    m = tab(lambda i, j: (plus[i] * z[j] - z[i] * plus[j]) / math.sqrt(2))
    return m, modes


def interferometers(m, results):
    laws = {}
    specs = [(f"left-{n}", n, A, B, True, False) for n in (1, 8, 32, 128)]
    specs.extend(
        [
            ("right-128", 128, B, A, True, False),
            ("spatial", 1, 1, 1, False, False),
            ("unfiltered", 1, A, B, False, False),
            ("collinear", 128, A, B, True, True),
        ]
    )
    for name, n, a, b, f, collinear in specs:
        v = m
        loss = {}
        for k, (axis, angle) in enumerate(
            (
                (CARTESIAN[0], 1),
                (CARTESIAN[0] if collinear else CARTESIAN[1], 1),
                (CARTESIAN[0], -1),
                (CARTESIAN[0] if collinear else CARTESIAN[1], -1),
            ),
            start=1,
        ):
            before = inner(v, v).real
            v = pulse(v, axis, angle * math.pi, n, a, b, f)
            p = inner(v, v).real
            loss[f"leg {k} refusal"] = (before - p) / 2
        amp = inner(m, v)
        for k, value in enumerate((amp.real, amp.imag, p)):
            near(value, results["fringe_real_imag_signal_survival"][name][k], name)
        for q, t in (("X", amp.real), ("Y", amp.imag)):
            laws[f"fringe/{name}/{q}"] = {
                **loss,
                "bright": (1 + p + 2 * t) / 4,
                "dark": (1 + p - 2 * t) / 4,
            }
    for name, a, b, f in (
        ("left", A, B, True),
        ("right", B, A, True),
        ("spatial", 1, 1, False),
    ):
        v = m
        loss = {}
        angles = (math.pi / 2,) * 4 if f else (math.pi, math.pi, 0.0, 0.0)
        for k, angle in enumerate(angles, start=1):
            before = inner(v, v).real
            v = pulse(v, CARTESIAN[0], angle, 32 if f else 1, a, b, f)
            p = inner(v, v).real
            loss[f"leg {k} refusal"] = (before - p) / 2
        amp = inner(m, v)
        for k, value in enumerate((amp.real, amp.imag, p)):
            near(
                value,
                results["direct_turn_real_imag_survival"][name][k],
                name + " direct full turn",
            )
        for q, t in (("X", amp.real), ("Y", amp.imag)):
            laws[f"direct/{name}/{q}"] = {
                **loss,
                "bright": (1 + p + 2 * t) / 4,
                "dark": (1 + p - 2 * t) / 4,
            }
    return laws


def self_weights(m):
    mass = inner(m, m).real
    rho = tab(lambda i, j: sum(m[i][k] * m[j][k].conjugate() for k in IND))
    purity = inner(rho, rho).real / mass**2
    return {1: (1 + purity) / 2, -1: (1 - purity) / 2}


def compare(m, strength):
    if strength is None:
        return {"unchecked": m}
    # Equal endpoint purities on each normalized pure pair.
    flags = self_weights(m)
    states = {}
    for a, wa in flags.items():
        for b, wb in flags.items():
            for h in (1, -1):
                e, o = (math.sqrt((1 + t * h * strength) / 2) for t in (1, -1))
                states[f"{a},{b},{h}"] = tab(
                    lambda i, j: math.sqrt(wa * wb)
                    * ((e + o) * m[i][j] + (e - o) * m[j][i])
                    / 2
                )
    return states


def endpoint_records(vectors, modes):
    probs = {}
    for word, m in vectors.items():
        for index, u in enumerate(modes):
            for j, v in enumerate(modes):
                amp = sum(
                    (u[k] * v[col]).conjugate() * m[k][col] for k in IND for col in IND
                )
                probs[f"{word}/{1 - index}/{1 - j}"] = abs(amp) ** 2
    return probs


def receiver_records(vectors, modes):
    probs = {}
    for word, m in vectors.items():
        mass = inner(m, m).real
        flags = self_weights(m)
        for i, u in enumerate(modes):
            r = sum(
                abs(sum(u[k].conjugate() * m[k][col] for k in IND)) ** 2 for col in IND
            )
            for aa, wa in flags.items():
                for bb, wb in ((1, 2 / 3), (-1, 1 / 3)):
                    for h in (1, -1):
                        # Trace against the outside meter after a crossed read with a tracial stock.
                        probs[f"{word}/{aa},{bb},{h}/{1 - i}"] = (
                            wa * wb * (mass / 3 + r + 2 * h * r / 3) / 4
                        )
    return probs


def all_hands(m, modes, results):
    laws = {}
    for hand, (a, b) in (("left", (A, B)), ("right", (B, A))):
        v = pulse(m, CARTESIAN[0], math.pi, 128, a, b, True)
        refused = 1 - inner(v, v).real
        near(
            1 - refused,
            results["addressed_measurements"][hand + " preparation pass"],
            hand,
        )
        for action, strength in (
            ("open", None),
            ("weak", 0.6),
            ("sharp", 1.0),
            ("frame", None),
        ):
            states = compare(v, strength)
            laws[f"hand/{hand}/{action}/endpoints"] = {
                "preparation refusal": refused,
                **endpoint_records(states, modes),
            }
            if action != "frame":
                laws[f"hand/{hand}/{action}/receiver"] = {
                    "preparation refusal": refused,
                    **receiver_records(states, modes),
                }
    for action in ("open", "weak", "sharp", "frame"):
        for sensor in (
            ("endpoints",) if action == "frame" else ("endpoints", "receiver")
        ):
            u, v = (laws[f"hand/{h}/{action}/{sensor}"] for h in ("left", "right"))
            tv = sum(abs(u[k] - v[k]) for k in u) / (2 * (1 - refused))
            near(
                tv,
                results["addressed_measurements"][
                    f"{action} {sensor} TV given accepted pulse"
                ],
                action,
            )
    return laws


def phase_laws(m, results):
    prep = pulse(m, CARTESIAN[0], math.pi, 128, A, B, True)
    mass = inner(prep, prep).real
    tr = sum(prep[i][i] for i in IND) / 3
    laws = {}
    for name, phase in (
        ("zero", 1),
        ("quarter", 1j),
        ("opposite-quarter", -1j),
        ("half", -1),
    ):
        w = tab(lambda i, j: prep[i][j] + (phase - 1) * tr * CARTESIAN[i][j])
        words = {k: inner(v, v).real for k, v in compare(w, 1).items()}
        for col, idx in ((0, 0), (2, 1)):
            p = sum(v for k, v in words.items() if k.split(",")[col] == "1") / mass
            near(
                p,
                results["phase_self_positive_cross_positive"][name][idx],
                name + " replica flag",
            )
        laws["phase/" + name] = {"preparation refusal": 1 - mass, **words}
    return laws


def bounded(n, p, k, where):
    check(type(k) is int and 0 <= k <= n, where)
    if abs(p) < 1e-12:
        check(k == 0, where + " impossible outcome")
        return
    p = min(1.0, max(0.0, p))
    radius = math.sqrt(2 * n * p * (1 - p) * LOG) + 2 * LOG / 3
    check(abs(k - n * p) <= radius, where + " outside simultaneous Bernstein bounds")


def verify(results, records):
    golden = (1 + math.sqrt(5)) / 2
    check(
        results["charged_tag"] == 1 and results["source_opportunities"] == [163, 131],
        "archive enrollment",
    )
    near(
        results["source_axis"][2],
        golden / math.sqrt(1 + golden**2),
        "source orientation",
    )
    check(
        results["donor_bond"] == [1, 7] and results["receiver_bond"] == [1, 5],
        "source bookings",
    )
    check(
        results["starts_per_bank"] == N and results["seeds"] == [650051, 650053],
        "bank size or counter streams",
    )
    check(
        float(results["collective_algebra_max_operator_residual"]) < 1e-13,
        "collective algebra",
    )
    m, modes = source()
    laws = {
        **interferometers(m, results),
        **all_hands(m, modes, results),
        **phase_laws(m, results),
    }
    survival = 0.999997835029
    near(survival, results["source_survival"], "source survival")
    source_probs = [1 - survival, survival / 4, survival / 4, *([survival / 8] * 4)]
    calls = 0
    check(
        set(records) == {f"{s}/{name}" for s in results["seeds"] for name in laws},
        "bank list",
    )
    for key, bank in records.items():
        _, name = key.split("/", 1)
        counts = bank["source"]
        check(len(counts) == 7 and sum(counts) == N, key + " source total")
        for p, k in zip(source_probs, counts):
            bounded(N, p, k, key)
        terminal = bank["outcomes"]
        n = counts[-1] + counts[-2]
        check(sum(terminal.values()) == n, key + " enrollment")
        expect = laws[name]
        near(sum(expect.values()), 1, key)
        check(set(terminal) == set(expect), key + " outcome labels")
        for label, p in expect.items():
            bounded(n, p, terminal[label], key + "/" + label)
        calls += len(expect) + 7
    check(calls + 64 <= BOUND_TESTS, "familywise trial budget")
    return laws


def observations(results, banks):
    for seed in results["seeds"]:
        print("Station", seed)
        for phase in ("zero", "quarter", "opposite-quarter", "half"):
            counts = banks[f"{seed}/phase/{phase}"]["outcomes"]
            n = sum(counts.values()) - counts["preparation refusal"]
            aa, ab = (
                sum(v for k, v in counts.items() if "," in k and k.split(",")[i] == "1")
                / n
                for i in (0, 2)
            )
            print(f"  {phase:16s} replica + {aa:.6f}  crossed + {ab:.6f}")
        for name in ("left-128", "spatial", "unfiltered", "collinear"):
            row = banks[f"{seed}/fringe/{name}/X"]["outcomes"]
            n = sum(row.values())
            print(
                f"  {name:12s} real fringe {(row['bright'] - row['dark']) / n:+.6f} ± {math.sqrt(2 * LOG / n):.6f}"
            )
        for mode in ("left", "spatial"):
            row = banks[f"{seed}/direct/{mode}/X"]["outcomes"]
            n = sum(row.values())
            print(
                f"  full {mode:8s} real fringe {(row['bright'] - row['dark']) / n:+.6f} ± {math.sqrt(2 * LOG / n):.6f}"
            )
        for mode, sensor in (
            ("open", "endpoints"),
            ("weak", "endpoints"),
            ("sharp", "endpoints"),
            ("open", "receiver"),
            ("sharp", "receiver"),
        ):
            readings, rs = [], []
            for hand in ("left", "right"):
                counts = banks[f"{seed}/hand/{hand}/{mode}/{sensor}"]["outcomes"]
                n = sum(counts.values()) - counts["preparation refusal"]
                idx = -2 if sensor == "endpoints" else -1
                readings.append(
                    sum(
                        int(label.split("/")[idx]) * v
                        for label, v in counts.items()
                        if "/" in label
                    )
                    / n
                )
                rs.append(math.sqrt(2 * LOG / n))
            print(
                f"  {mode:5s} {sensor:9s} signed hand contrast {(readings[1] - readings[0]) / 2:+.6f} ± {sum(rs) / 2:.6f}"
            )


if __name__ == "__main__":
    receipt = json.loads((HERE / "results.json").read_bytes())
    raw = gzip.decompress((HERE / "records.json.gz").read_bytes())
    check(sha256(raw).hexdigest() == receipt["raw_uncompressed_sha256"], "raw digest")
    records = json.loads(raw)
    verify(receipt, records)
    observations(receipt, records)
    print(
        "All original starts and registered endpoint/receiver joint bins passed the simultaneous 99% checks."
    )
