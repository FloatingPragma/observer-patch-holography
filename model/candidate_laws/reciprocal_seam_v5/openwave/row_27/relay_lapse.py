"""Independent finite comparison on the two v5 World fork 204 receiver settings."""

from flint import arb, ctx


def continuation(counts):
    return (
        [0] + [x + 2 * y + z for x, y, z in zip(counts, counts[1:], counts[2:])] + [0]
    )


def test_lapse():
    n = 24
    # Two sharp fair AC marks per step. Interior survival word counts.
    a = [0] + [1] * (n - 1) + [0]
    for _ in range(2 * n * n):
        a = continuation(a)
    b = continuation(a)
    z = sum(x * y for x, y in zip(a, b, strict=True))
    loss_num = 4 * sum(a) - sum(b)
    sites = (14, 16, 18)
    with ctx.workprec(192):
        t = arb.pi() / n
        mass = t.sin() / t
        k = arb.pi() / 4
        radius = {i: (i * t / 2).sin() for i in sites}
        lapse = {i: (i * t / 2).cos() for i in sites}
        K = {i: 1 / (radius[i] * lapse[i] ** 2) for i in sites}
        F = {i: -2 * (i * t).cos() / (i * t).sin() for i in range(14, 22)}
        # Finite-depth conductance = a_i a_{i+1} / z. The origin cancels.
        finite = {14: F[14]}
        for i in range(14, 21):
            step = arb(z * loss_num) / (4 * sum(a) * a[i] * a[i + 1]) / (k * mass)
            finite[i + 1] = finite[i] + step
            assert abs(finite[i + 1] - F[i + 1]) < arb("1e-14")

        for f in (F, finite):
            w = (f[18] - f[16]) / (f[18] - f[14])
            gap = w * K[14] + (1 - w) * K[18] - K[16]
            minimum = mass * gap * (f[21] - f[20]) / (f[21] + f[20] - 2 * f[16])
            assert arb(".10657") < minimum < arb(".10659")

            # Loading at the original receiver, fixed station labels.
            h = {i: lapse[i] * mass * (f[20] - f[i]) for i in sites}
            vacuum = {
                i: -mass * K[i] - radius[i] ** 2 * h[i] / lapse[i] ** 2 for i in sites
            }
            assert arb("-4.21580") < vacuum[18] - vacuum[14] < arb("-4.21578")
            assert arb("-2.43761") < 2 * (h[18] - h[14]) < arb("-2.43759")

            # Degenerate controls. A clock may depend on local
            # admission alone if only one receiver or two stations are tested.
            def score(i, q, s, grid=f):
                return K[i] + q * (grid[s] - grid[i])

            line = (K[18] - K[14]) / (f[18] - f[14])
            for s in (20, 21):
                assert abs(score(14, line, s) - score(18, line, s)) < arb("1e-30")
                for i in sites:
                    q = -K[i] / (f[s] - f[i])
                    assert abs(score(i, q, s)) < arb("1e-30")


def test_marks():
    from ... import dynamics

    choices = {(a, (0,)) for a in ((4, 0), (0, 4))}
    for word, flux in choices:
        sector = dynamics.launch(word, flux)
        reports = dynamics.distribution(dynamics.release(sector, ((0, 1),), 1))
        assert set(reports) == choices
        assert all(abs(v - 0.5) < 1e-13 for v in reports.values())
