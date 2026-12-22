"""The probability of arrival constrains every two-dimensional sender code."""

from flint import arb, arb_mat, ctx

from ..duet_paid.release import layout


def determinant(payment, spare=0):
    """Use four stops for the neutral packet and seven for a paid packet."""
    if payment not in range(33) or spare < 0:
        raise ValueError("Check payment and background")
    adj = layout()[0]
    with ctx.workprec(192):
        p = ((arb(5).sqrt() - 3) / 32 - arb(spare) / 64).exp()
        theta = p * payment / 64
        h = p**2 * theta.sin() / theta if payment else p**2
        b = (theta / 2).sin() ** 2
        v = [(h / 3).sqrt()] * 3 + [(1 - h - b).sqrt(), b.sqrt()]
        coin = arb_mat(
            [[2 * v[i] * v[j] - int(i == j) for j in range(5)] for i in range(5)]
        )
        x = [arb_mat(5, 4) for _ in adj]
        # One transverse column and the three invariant columns.
        for i in range(3):
            x[0][i, 0] = arb([1, -1, 0][i]) / arb(2).sqrt()
            x[0][i, 1] = 1 / arb(3).sqrt()
        x[0][3, 2] = x[0][4, 3] = 1
        rows = []
        size = 4 if payment else 3
        for n in range(1, 12 if payment else 9):
            y = [coin * part for part in x]
            for i, contacts in enumerate(adj):
                for col in range(4):
                    for port, j in enumerate(contacts):
                        x[i][port, col] = y[j][adj[j].index(i), col]
                    x[i][3, col] = y[i][3, col]
                    x[i][4, col] = -y[i][4, col]
            if n >= 5:
                effect = x[13].transpose() * x[13]
                rows.append(
                    [effect[0, 0]]
                    + [effect[i, j] for i in range(1, size) for j in range(i, size)]
                )
        return arb_mat(rows).det()


if __name__ == "__main__":
    for w in range(33):
        print(w, determinant(w), determinant(w, 16))
