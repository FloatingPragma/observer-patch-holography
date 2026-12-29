"""Two exchanges of opposite reports. Each word carries only the next local relay."""


def code(x, y, limit):
    assert abs(x) <= limit and abs(y) <= limit
    return (2*limit+1)*x+y


def split(value, limit):
    x, y = divmod(value+limit, 2*limit+1)
    assert abs(x) <= limit
    return x, y-limit


def width(power):
    # Both directed lists are packed through the first reflection only.
    if power < 2:
        b = 45**power
        return 2*b*(b+1)
    return 225*49*45**(power-2)


class Twice:
    """Keep the original term at each endpoint while the two lists circulate."""

    def launch(self, home, others, left, right, near, back):
        def terms(page, sign):
            return 5*sign+page.x+page.w, (sign-page.x)//2

        base, reports = [], []
        for k, j in enumerate(near):
            a, x = terms(others[j].word[back[j]], left[k])
            b, y = terms(home.word[k], right[k])
            base.append((a, b))
            reports.append((code(x, y, 1), code(y, x, 1)))
        self.saved = tuple((base[k-1][0], base[k][1]) for k in range(3))
        return tuple((reports[k-1][0], reports[k][1]) for k in range(3))

    def advance(self, t, data):
        # Reflect the inward list about the inward mean, and the outward list
        # about the outward mean. The latter runs through the transpose map.
        limit = 1 if t == 4 else 45
        values = [[split(v, limit) for v in row] for row in data]
        means = [[(30//len(row))*sum(column) for column in zip(*row, strict=True)]
                 for row in values]

        def entry(i, k):
            j = (i+(1 if k else -1)) % 3
            forward, backward = values[j][1-k]
            a = means[j][0]-15*forward
            if t == 4:
                return code(a, means[j][1]-15*backward, 45)
            # Add the reverse result on the same directed contact.
            b = means[i][1]-15*values[i][k][1]
            return self.saved[i][k]*225+2*(a+b)

        return tuple((entry(k, 0), entry(k, 1)) for k in range(3))
