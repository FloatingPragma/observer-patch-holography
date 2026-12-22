"""Anytime 99% joint slope interval from eligible upper-block price counts."""

from math import fsum, log, log1p


def sharp_interval(yes, no, threshold=200):
    """Invert a beta(1/2,1/2) mixture likelihood ratio on one binary stream."""
    n = yes + no
    if n == 0:
        return [0.0, 1.0]
    assert yes >= 0 and no >= 0 and threshold > 1

    # Beta(yes+1/2,no+1/2)/pi = C(2y,y) C(2w,w)/(4**n C(n,y)).
    # Products of adjacent factors avoid subtracting nearly equal log factorials.
    def wallis(k):
        return fsum(log1p(-0.5 / j) for j in range(1, k + 1))

    k = min(yes, no)
    logmix = (
        wallis(yes) + wallis(no) - fsum(log1p((n - k) / j) for j in range(1, k + 1))
    )

    def boundary(outside):
        inside = yes / n
        if outside == inside:
            return inside
        for _ in range(55):
            p = (outside + inside) / 2
            if p in (0, 1):
                break
            # Outward rounding allowance in log likelihood, a numerical bound.
            if logmix - yes * log(p) - no * log1p(-p) > log(threshold) + 1e-6:
                outside = p
            else:
                inside = p
        return outside

    return [boundary(0.0), boundary(1.0)]


def slope_interval(sharp):
    """Accept the pre-stop sharp Counter from carrier.observations()."""
    data = {}
    for q in (6, 7):
        yes, no = sharp[q, 1], sharp[q, 0]
        assert yes and no
        data[q] = dict(
            ready=yes, wait=no, rate=yes / (yes + no), bounds=sharp_interval(yes, no)
        )
    a, b = data[6], data[7]
    return dict(
        threshold=200,
        simultaneous_coverage=0.99,
        floor=a,
        extra_half=b,
        slope=2 * log(a["rate"] / b["rate"]),
        slope_bounds=[
            2 * log(a["bounds"][0] / b["bounds"][1]),
            2 * log(a["bounds"][1] / b["bounds"][0]),
        ],
    )
