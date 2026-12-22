"""Interval proof of the common bound on contamination from higher frequencies."""

from flint import arb, arb_mat, ctx
from .run import SITES, run


def positive(matrix):
    """Prove positive definiteness by symmetric elimination without pivoting."""
    for k in range(20):
        if not matrix[k, k] > 0:
            raise ValueError("Uncertified pivot")
        for i in range(k + 1, 20):
            ratio = matrix[i, k] / matrix[k, k]
            for j in range(k + 1, 20):
                matrix[i, j] -= ratio * matrix[k, j]


def certify(w, site, first=0):
    if w not in (16, 32) or not 0 <= first < site < 20:
        raise ValueError("Check comparison")
    with ctx.workprec(160):
        p = [
            ((arb(5).sqrt() - 4) / 32 - arb(int(i in (first, site))) / 4).exp()
            for i in range(20)
        ]
        a = arb_mat(20, 20)
        for i, adj in enumerate(run.layout()[0]):
            a[i, i] = (p[i] * w / 64) ** 2
            for j in adj:
                g = 2 / (3 * (1 / p[i] + 1 / p[j]))
                a[i, i] += g * p[i]
                a[i, j] = -g * (p[i] * p[j]).sqrt()
        norm = sum(1 / x for x in p)
        f = arb_mat([[1 / (x * norm).sqrt()] for x in p])
        mean = (f.transpose() * a * f)[0, 0]
        residual = a * f - f * mean
        var = (residual.transpose() * residual)[0, 0]
        cutoff = arb(244 if w == 16 else 373) / 1000
        raised = a + f * f.transpose()
        for i in range(20):
            raised[i, i] -= cutoff
        positive(raised)
        ceiling = arb(2 if w == 16 else 34) / 1000
        if not (0 < mean < cutoff < 2 and var < ceiling * (cutoff - mean) ** 2):
            raise ValueError("Higher modes unresolved")
        if w == 32:
            # At lower squared payment t, the separation is at least
            # cutoff - max(p^2)/4 + t*(max(p^2) - 4*mean).
            fastest = ((arb(5).sqrt() - 4) / 16).exp()
            if not (cutoff > fastest / 4 and fastest > 4 * mean):
                raise ValueError("No uniform separation")
            if not (
                arb("0.830") < 4 * (mean - var / (cutoff - mean))
                and 4 * mean < arb("0.852")
            ):
                raise ValueError("Unresolved work bounds")
        return var / (cutoff - mean) ** 2


def all_pairs():
    """No addresses enter the uniform payment reader."""
    for j in range(1, 20):
        for i in range(j):
            certify(32, j, i)


if __name__ == "__main__":
    all_pairs()
    for w in (16, 32):
        for site in SITES:
            print(w, site, certify(w, site))
