"""Finite converse for pooled material, clock and primary records. No sky inputs."""
from hashlib import sha256
import gzip
import json
from math import isqrt, log
from pathlib import Path
import sys

from mpmath import iv
import numpy as np

HERE = Path(__file__).resolve().parent
RS = HERE.parents[2]
RUNS = RS / "runs"
SLICE = RUNS / "level202-r7904"
TABLE = "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"
RUN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
RELEASE = "20261203-electric-seams-v1"
TICKS = np.array([0] + [1, 11]*12 + [2]*132)
EXPOSURE, INDEX = np.unique(TICKS, return_inverse=True)
D = 2**32
P_STAR = 1.6309682414
SUCCESS = .99


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def tables():
    raw = gzip.decompress((RS / "coupled/tables.bin.gz").read_bytes())
    assert sha256(raw).hexdigest() == TABLE and raw[:8] == b"RSCPv2\0\0"
    offset = 8 + 20736 + 3600 + 60
    length = np.frombuffer(raw, np.uint8, 120, offset).astype(int)
    data = np.frombuffer(raw, "<f8", offset=offset+120+1440)
    i = 120*157*24*2
    held = data[:i].reshape(120, 157, 24, 2).copy()
    held[:, :, 22:] = .5
    corr = data[i:].reshape(120, 157, 3, 3, 2)
    formed = np.full((120, 157, 9, 2), .5)
    formed[:, :, 6:] = (1+corr[:, :, 2])/2
    return length, held.clip(0, 1), formed.clip(0, 1)


def clocks():
    """Four independent arms, in the order of byte 33. Enclose each probability."""
    iv.dps = 45
    result = np.empty((9, 4, 4))
    for (length, i, bit), _ in np.ndenumerate(result):
        count = 12*length*(1+bit//2)+12+int(EXPOSURE[i])
        phase = (5-iv.sqrt(5))*count*iv.pi/12
        p = iv.mpf(1)/6 + (iv.cos if bit % 2 == 0 else iv.sin)(phase)/(4*iv.sqrt(3))
        result[length, i, bit] = float(p.mid)
        assert abs(p-iv.mpf(float(p.mid))) < iv.mpf("1e-14")
    return result


def joint(p):
    bits = (np.arange(2**p.shape[-1])[:, None] >> np.arange(p.shape[-1])) % 2
    return np.where(bits, p[..., None, :], 1-p[..., None, :]).prod(-1)


def upper(p):
    # One full grid unit of padding exceeds roundoff in these <=4-factor products.
    return (p*D).astype(np.int64)+2


def moment_bound(p, ref):
    """Integer upper numerator over D² for sum p (p/ref)^(1/4)."""
    a = upper(p)
    # A subprobability suffices. Make it strictly positive, even at a dark output.
    n = ref.shape[-1]
    b = (ref*(D-2*n)).astype(np.int64)+1
    assert np.all(b > 0) and np.all(b.sum(-1) <= D)
    a, b = np.broadcast_arrays(a, b)
    # Cache repeated integer pairs within a chart.
    seen = {}

    def term(aa, bb):
        key = int(aa), int(bb)
        if key not in seen:
            u, v = key
            root = isqrt(isqrt((u*D**4)//v))+1
            assert root**4*v >= u*D**4
            seen[key] = u*root
        return seen[key]

    return np.frompyfunc(term, 2, 1)(a, b).sum(-1)


def scan(length, held, formed):
    hand = joint(clocks())
    # p is conditioned on the random analyzer. q is one fixed reference per
    # analyzer, averaged over classes, then uniformly within each class.
    mh = moment_bound(hand, hand.mean(axis=1, keepdims=True))
    max_timing = np.zeros(120, dtype=np.int64)
    peaks = {}
    for label, prob in (("held", held), ("formed", formed)):
        best = 0
        for chart, (d, arms) in enumerate(zip(length, prob, strict=True)):
            p = joint(arms)
            v = np.stack([upper(p[INDEX == k]).max(0) for k in range(4)])
            # Timing revealed. Four hand clicks conditional on timing add no information.
            max_timing[chart] = max(max_timing[chart], v.sum((0, 2)).max())
            ref = np.mean([p[INDEX == k].mean(0) for k in range(4)], axis=0)
            f = moment_bound(p, ref).sum(-1)*mh[d, INDEX]
            x = int(np.argmax(f))
            if int(f[x]) > best:
                best, address = int(f[x]), [chart, x]
        den = prob.shape[2]*D**4
        assert best**4*100 < 124*den**4
        peaks[label] = dict(chart_trial=address, upper_numerator=str(best),
                            denominator=str(den), fourth_power=(best/den)**4)
    assert int(max(max_timing))*10 < 70*D
    return peaks, max_timing


def receipts(length, held, formed):
    index = json.loads((RUNS/"manifest.json").read_text())
    ref = index["runs"][0]
    assert index["release"] == RELEASE and ref["level"] == 1
    path = RUNS/"level1-seed2026120113.npz"
    assert digest(path) == ref["archive_sha256"]
    with np.load(path) as z:
        rows, peers, electric = z["primary_rows"], z["neighbors"], z["electric"]
    assert sha256(rows.tobytes()).hexdigest() == ref["primary_rows_sha256"]
    grants = np.flatnonzero(rows[:, 22] == 1)
    assert len(set(grants//4)) == len(grants) == 14
    births = 0
    for a, r in enumerate(rows):
        if r[2] == 2:
            b = peers[a, r[3]]
            assert peers[b, rows[b, 3]] == a
            assert electric[a, r[3]] == -electric[b, rows[b, 3]]
            births += int(a < b)
    assert births == 3
    h = joint(clocks())
    for a in grants:
        r = rows[a].astype(int)
        b = peers[a, r[23]]
        c, x, blade = r[24], r[29], r[30]
        out = 12*length[c]+TICKS[x]+12
        assert int.from_bytes(rows[a, 40:42].tobytes(), 'little') == out
        assert int.from_bytes(rows[a, 42:44].tobytes(), 'little') == out+12*length[c]
        assert h[length[c], INDEX[x], r[33]] > 0
        if r[2] == 1:
            p, bits = held[c, x, blade], r[31:33]
        else:
            own, axis = r[34] % 4, r[34]//4
            p = formed[c, x, own*3+axis] if b == peers[a, r[3]] or axis == 2 else np.array([.5, .5])
            bits = np.isin(r[35:37], [0, 3])
        assert joint(p)[int(bits[0])+2*int(bits[1])] > 0
    return dict(file_sha256=digest(path), manifest_sha256=digest(RUNS/"manifest.json"),
                primary_sha256=ref["primary_rows_sha256"], grants=len(grants), births=births)



def repeated_control(held, formed, grants, owners):
    """Choose the same ten trials for all active charts without disclosing their indices."""
    # Use *joint* analyzer and click events. For formed stocks only use Z,Z,
    # which is readable on both routes. No clock, exposure or sign collar.
    signals = [p/den for c in [30, 31] for p, den in
               [(held[c].reshape(157, -1), 24), (formed[c, :, 8], 9)]]
    dist = np.minimum.reduce([abs(a[:, None]-a[None, :]).max(-1) for a in signals])
    chosen = [0]
    gaps = []
    for _ in range(9):
        gap = dist[chosen].min(0)
        chosen.append(int(gap.argmax()))
        gaps.append(float(gap.max()))
    # Keep a conservative rational separation and use a strict one-third margin.
    delta = int(min(gaps)*10**6-1)
    assert delta > 0
    margin = delta/3e6
    repeats = int(log(2*48*grants/(1-SUCCESS))/(2*margin**2))+1
    return dict(inputs=chosen, joint_gap_lower=delta/1e6, repetitions_per_grant=repeats,
                nats_per_owner=grants*log(len(chosen))/owners)


def measure():
    run = json.loads((SLICE/"manifest.json").read_text())
    assert digest(SLICE/"manifest.json") == RUN and run["release"] == RELEASE
    for prefix, key in (("coupled_run", "native"), ("electric_run", "electric")):
        assert digest(RS/f"coupled/{prefix}.cpp") == run[key+"_kernel_sha256"]
    path = SLICE/"material/summary.json"
    assert digest(path) == run["files"]["level202-r7904/material/summary.json"]["sha256"]
    data = json.loads(path.read_text())
    length, held, formed = tables()
    pilot = receipts(length, held, formed)
    peaks, timing = scan(length, held, formed)
    counts = data["core_signed_chart_counts"]
    g = sum(counts)
    b = data["strict_all_owners"]  # Includes the entire halo as a conservative allowance.
    n = data["reported_owners"]
    assert g == data["core_probe_status_counts"][1] and n == run["reporting_owners"]
    sphere = 20*4**202
    assert 4*1.24 < np.exp(P_STAR)
    return dict(repetition_control=repeated_control(held, formed, g, n),
                release=RELEASE, table_sha256=TABLE, level1=pilot,
                quarter_area_nats_per_owner=P_STAR/4, minimum_success=SUCCESS,
                click_comparison=dict(moment_maxima=peaks, bound_per_grant=1.24,
                    sphere_owners=str(sphere),
                    nats_per_owner=(2*log(2)+log(1.24))/4+5*log(2/SUCCESS)/sphere),
                counted_exposures=dict(level202_manifest_sha256=RUN, summary_sha256=digest(path),
                    reporting_owners=n, grants=g, strict_including_halo=b,
                    active_chart_bounds={str(i): int(timing[i])/D for i, k in enumerate(counts) if k},
                    max_all_charts=int(max(timing))/D,
                    nats_per_owner_using_seven=(b*log(2)+g*log(7)-log(SUCCESS))/n,
                    command_copy_nats_per_owner=g*log(157)/n))


if __name__ == "__main__":
    target = HERE/"readings.json"
    data = json.dumps(measure(), indent=2, allow_nan=False)+"\n"
    if sys.argv[1:] == ["--check"]:
        if target.read_text() != data:
            raise SystemExit("Receipt mismatch")
    elif not sys.argv[1:]:
        target.write_text(data)
    else:
        raise SystemExit("usage: measure.py [--check]")
    print(data, end="")
