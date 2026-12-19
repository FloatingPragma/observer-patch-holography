"""Bound the two-visit obstruction by rebuilding the gate products from the two deliveries."""

import json

from flint import acb, acb_mat, arb, arb_mat, ctx
import numpy as np

from ...unison_loom import later, reader, relativity as kg
from ..conditional_entropy import interval as iv
from . import read


def product(xs):
    result = iv.eye()
    for m in xs:
        result = m * result
    return result


def field(m, tape, gain, *, link_after=None):
    """Loop traces after two writes, or links after a specified active write."""
    stop = 2 if link_after is None else link_after
    if not 0 <= stop <= len(gain):
        raise ValueError("requested link outside active history")
    unit = iv.eye()
    basis = {j: iv.rays(j) for j in (0, 1, 5)}
    Y = acb_mat(5, 5)
    for j in range(5):
        Y[j, j] = acb(0, 1) / (3 if j < 3 else -2)
    links = []
    for e, port in enumerate(m.port):
        p, q = basis[port]
        angle = (arb(float(tape["lo"][0, e])) - arb(float(tape["hi"][0, e]))) / arb(
            12
        ).sqrt()
        phase = acb(0, angle).exp()
        links.append(unit + p * (phase - 1) + q * (phase.conjugate() - 1))
    electric = [acb_mat(5, 5) for _ in links]
    for t in range(stop + 1):
        if t == stop and link_after is not None:
            return links
        total = [acb_mat(5, 5) for _ in links]
        signal = {}
        for rings, indices, backward in m.rings:
            for h, edges, flags in zip(rings, indices, backward, strict=True):
                turns = [
                    iv.adjoint(links[e]) if flip else links[e]
                    for e, flip in zip(edges, flags, strict=True)
                ]
                if t == stop:
                    U = product(turns)
                    signal[int(h)] = sum(U[j, j] for j in range(3)), U[3, 3] + U[4, 4]
                    continue
                for j, e in enumerate(edges):
                    # Start immediately before a forward crossing and after a reverse crossing.
                    r = j + int(flags[j])
                    loop = product(turns[r:] + turns[:r])
                    total[e] = total[e] + loop * (
                        (-6 if flags[j] else 6) * arb(1) / len(edges)
                    )
        if t == stop:
            return signal
        for e, A in enumerate(total):
            anti = (A - iv.adjoint(A)) / 2
            grad = anti - unit * (sum(anti[j, j] for j in range(5)) / 5)
            electric[e] = electric[e] + Y * int(gain[t, e]) - grad / 3
            links[e] = links[e] * (electric[e] / 3).exp()


def projection(info, frame, edges, actual):
    """Keep the calibrated finite projection fixed in the two experiments."""
    inst = kg.instrument(info)
    P = inst["P"][:, :15]
    V = inst["V"][:, :15] * inst["sgn"][:, None]
    C = inst["C"] * inst["sgn"]
    basis = []
    for row in edges:
        e = row["edge"]
        cols = np.flatnonzero(C[e])
        basis.append(
            dict(
                P=P[e].tolist(),
                rings=[
                    dict(corner=int(j), sign=int(C[e, j]), V=V[j].tolist())
                    for j in cols
                ],
            )
        )
    if frame is not None:
        # Orthogonal changes of angular basis leave the obstruction intact.
        def bands(z, k):
            U = np.array(k(z))
            return [U[:, a:b] @ U[:, a:b].T for a, b in ((0, 3), (3, 8), (8, 15))]

        for get in (
            lambda z: [r["P"] for r in z],
            lambda z: [j["V"] for r in z for j in r["rings"]],
        ):
            np.testing.assert_allclose(
                bands(basis, get), bands(frame, get), atol=1e-10, rtol=0
            )
        for a, b in zip(frame, basis, strict=True):
            for j, k in zip(a["rings"], b["rings"], strict=True):
                if (j["corner"], j["sign"]) != (k["corner"], k["sign"]):
                    raise ArithmeticError("ring mismatch")
        basis = frame
    electric, loop, noisy = [], [], []
    for r, b in zip(edges, basis, strict=True):
        q = r["sign"]
        electric.append([arb(w) * q for w in b["P"]])
        for source, values in zip(actual, (loop, noisy)[: len(actual)], strict=True):
            z = [arb(0) for _ in range(15)]
            for ring in b["rings"]:
                A, B = source[ring["corner"]]

                def turn(x):
                    phase = acb(0, (x - r["lower"]) * q * ring["sign"])
                    return (
                        2 * (A * (phase / 9).exp()).imag
                        - 3 * (B * (-phase / 6).exp()).imag
                    ) / 5

                difference = turn(1) - turn(0)
                z = [v + difference * w for v, w in zip(z, ring["V"], strict=True)]
            values.append(z)
    return basis, (electric, loop, noisy)


def area_bounds(D, M, p, r, T, scale, entropy, g):
    """Conditional on additive Gaussian noise with covariance at least 1.49 I."""
    n, k = len(D), len(D[0])
    upper = arb(float(np.linalg.norm(np.array(D, dtype=float), 2) ** 2 * 1.001))
    for h in range(1, k + 1):
        block = arb_mat(
            [[upper * int(i == j) - M[i, j] for j in range(h)] for i in range(h)]
        )
        if not block.det() > 0:
            raise ValueError("spectral bound")
    v = [a * (1 - a) for a in p]
    norm = sum(
        (r[i, 0] ** 2 + sum(T[i, j] ** 2 / v[j] for j in range(i))) / v[i]
        for i in range(n)
    )
    R2 = upper * sum((1 + abs(2 * a - 1)) ** 2 / 4 for a in p) * 100 / 149
    rms = sum(v[i] * sum(d * d for d in D[i]) for i in range(n)) * 100 / 149
    # Give the reader the most precise instrument admitted by the covariance
    # floor. The actual instrument is a further independent Gaussian blur.
    gram = (arb_mat(D) * arb_mat(D).transpose()) * 100 / 149
    fourth = (
        rms**2
        + 2 * sum(v[i] * v[j] * gram[i, j] ** 2 for i in range(n) for j in range(n))
        + sum(v[i] * (1 - 6 * v[i]) * gram[i, i] ** 2 for i in range(n))
    )
    # Sum the entire tail using the fourth moment and the bound on each
    # remaining factor, instead of replacing the factorial by a looser one.
    tail = (R2.exp() - 1 - R2 - R2**2 / 2) / R2**2
    speed = (norm * fourth * tail).sqrt()
    if not speed > 0:
        raise ValueError("unresolved field response")
    gap = 2 * entropy / scale - norm / scale**2
    width = arb(2).log() * 4 * n
    # Full dynamic range of the actual completion count, then of all
    # four intervening signs per selected pair, even if all can vary.
    actual = arb(4).log() * sum(abs(int(x)) for x in g)
    return dict(
        tv_bound=((norm * R2**2 * rms * R2.exp() / 6).sqrt() / scale).str(12),
        fourth=fourth.str(12),
        score_square=norm.str(12),
        transaction_error_ceiling=(norm / scale**2).str(12),
        tv_fourth=(speed / scale).str(12),
        entropy_gap_floor=gap.str(12),
        count_span=actual.str(12),
        all_sign_span=width.str(12),
        required_span=(2 * entropy / speed).str(12),
        required_sd=(entropy / speed * (-rms / 4).exp()).str(12),
        count_error_floor=((gap - actual * speed / scale) / 2).str(12),
        sign_error_floor=((gap - width * speed / scale) / 2).str(12),
    )


def bound(D, g, *, calibrated=False):
    n = len(D)
    X = arb_mat(D)
    eye = arb_mat(np.eye(n, dtype=int).tolist())
    M = X.transpose() * X
    if not M.det() > 0:
        raise ValueError("uncertain rank")
    Q = eye - X * M.inv() * X.transpose()
    if not all(Q[i, i] > 0 for i in range(n)):
        raise ValueError("uncertain direction")
    slope = arb_mat([[-z * arb(4).log()] for z in g])
    r = Q * slope
    r = r / sum(abs(r[i, 0]) for i in range(n))
    entropy = (slope.transpose() * r)[0, 0]
    if not entropy > 0:
        raise ValueError("cannot separate entropy")
    p = [1 / (1 + arb(4) ** (-z)) for z in g]
    Z = arb_mat(
        [
            [r[i, 0] * (1 - 2 * p[i]) * Q[i, j] / Q[i, i] for j in range(n)]
            for i in range(n)
        ]
    )
    T = (Z + Z.transpose()) / 2
    c = 2 * (1 / arb(3).sqrt()).asin() / arb.pi()
    L = [(1 + c * abs(2 * a - 1)) / (2 * c * a * (1 - a)) for a in p]
    scale = sum(
        L[i] * (abs(r[i, 0]) + sum(L[j] * abs(T[i, j]) for j in range(i)))
        for i in range(n)
    )
    # A distinguishing higher moment of the existing detector, along its first angular axis.
    d = [v[0] for v in D]
    third = sum(d[i] ** 3 * (1 - 6 * p[i] * (1 - p[i])) * r[i, 0] for i in range(n))
    third += 3 * sum(
        d[i] ** 2 * (1 - 2 * p[i]) * sum(d[j] * T[i, j] for j in range(n) if j != i)
        for i in range(n)
    )
    if not abs(third) > 0 or not scale > 0:
        raise ValueError("inconclusive cubic")
    result = dict(
        entropy=entropy.str(13), third=third.str(13), radius=(1 / scale).str(13)
    )
    if calibrated:
        result.update(area_bounds(D, M, p, r, T, scale, entropy, g))
    return result


def memory(contrasts, free):
    """Smallest exact fixed-length label for the free sign count at a fixed cut."""
    values = {0}
    for gap in contrasts:
        values = {x + 2 + side * gap for x in values for side in (-1, 1)}
    book = sorted(values)
    bits = (len(book) - 1).bit_length()
    code = book.index(free)
    return dict(levels=book, bits=bits, code=code)


def check(job, cut, frame):
    _, info, tape = read.extract(job)
    m = reader.layout(info)
    book = read.words(info, m)
    approved = set(
        later.candidates(
            m, read.sphere._codes(info).reshape(m.n, -1, 3)[:, 1, 0].astype(int) // 27
        )
    )
    expected, free = [], []
    visits = read.sphere._codes(info).reshape(m.n, -1, 3)
    for row in cut["choices"]:
        e = row["edge"]
        assert e in approved and list(m.pair[e]) == row["homes"]
        a, b, c, d = book[1, e]
        q = int(a + b - 2)
        assert (
            q == row["sign"] and (a != 1) == row["initial"] and (c != 1) == row["lower"]
        )
        assert list(book[2, e, :2]) == [c, d] and (book[2, e, 2] != 1) == row["final"]
        assert c - a == row["first"] and book[2, e, 2] - c == row["second"]
        expected.append(row["like"][0] - row["like"][1])
        # Positive control on the original words. Equal partners leave
        # a free sign. Count them without using the inferred location odds.
        bits = 0
        for home, other in (row["homes"], row["homes"][::-1]):
            start = info["partners"][home].index(other)
            for shift in (1, 2):
                dt, slot = divmod(start + shift, 3)
                digit = int(visits[home, 1 + dt, slot])
                assert digit // 9 == digit % 9
                bits += int(digit // 27 == digit // 9 % 3)
        assert bits == 2 + (2 * row["lower"] - 1) * expected[-1]
        free.append(bits)
    forecast = field(m, tape, book[:, :, 2] - book[:, :, 0])
    measured = {
        i: (acb(a, b), acb(c, d))
        for i, (a, b, c, d) in enumerate(tape["rate"][2].tolist())
    }
    fixed, (E, B, F) = projection(info, frame, cut["choices"], (forecast, measured))
    result = {}
    for name, ref in cut["tests"].items():
        if "direction" not in ref:
            continue
        how, w = name.split("_")
        k = int(w)
        ids = list(range(len(expected))) if how == "electric" else cut["disjoint"]
        if how != "electric":
            if len({v["corner"] for i in ids for v in fixed[i]["rings"]}) != 2 * len(
                ids
            ):
                raise ValueError("shared loop")
        D = [
            E[i][:k] + ([] if how == "electric" else (B if how == "both" else F)[i][:k])
            for i in ids
        ]
        res = bound(D, [expected[i] for i in ids], calibrated=how != "paired")
        res["observed_free_signs"] = sum(free[i] for i in ids)
        res["memory"] = memory([expected[i] for i in ids], res["observed_free_signs"])
        np.testing.assert_allclose(
            float(arb(res["entropy"])), ref["slope"], rtol=1e-8, atol=1e-10
        )
        np.testing.assert_allclose(
            float(arb(res["radius"])), ref["margin"], rtol=1e-8, atol=1e-10
        )
        result[name] = res
    return fixed, result


def run(data, extra, large):
    here = read.HERE
    prior = json.loads((here / "response.json").read_bytes())
    path = here / "calibration.json"
    old = json.loads(path.read_bytes()) if path.exists() else {}
    frames, out = {}, {}
    with ctx.workprec(320):
        for job in read.jobs(data, extra, large):
            key = job[1]
            if key in prior:
                frames[key], out[key] = check(job, prior[key], old.get(key))
                print(key, out[key].get("both_8", out[key]["electric_8"]), flush=True)
    if prior.keys() != out.keys():
        raise ValueError("missing cut")
    if not old:
        path.write_text(json.dumps(frames, indent=1, allow_nan=False) + "\n")
    return out


if __name__ == "__main__":
    result = run(**vars(read.parser().parse_args()))
    (read.HERE / "interval.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
