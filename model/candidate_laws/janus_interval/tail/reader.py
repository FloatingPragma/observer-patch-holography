"""Read the probes locally. Use the supplied chart only for completion and prediction."""

def observe(first, second, distance):
    """Just two sequences of own negative-product bits and the envelope position."""
    if distance < 1:
        raise ValueError("The sender cannot receive its own test")
    fronts = []
    contrast = 0
    anchor = None
    for t, own in enumerate((first, second), 1):
        arrival = t + distance
        if arrival+1 >= len(own):
            raise ValueError("Incomplete response")
        rate = own[0] ^ own[1]
        if anchor is not None and anchor != rate:
            raise ValueError("Receiver calibration changed")
        anchor = rate
        passive = own[0] ^ (rate if arrival % 4 in (1, 2) else 0)
        fronts.append(own[arrival] ^ passive)
        # Position -1 repeats the opening. It is never the last product.
        contrast ^= own[arrival+1] ^ own[max(0, arrival-3)]
    if fronts[0] != fronts[1]:
        raise ValueError("Different leading response")
    return anchor, fronts[0], contrast


def candidates(near, observed):
    """Solve Lk=0 with the observed bits. Return one solution and the nullity."""
    rows = [(1 << i | sum(1 << j for j in contacts), 0)
            for i, contacts in enumerate(near)]
    rows.extend((1 << h, v) for h, v in observed.items())
    return solve(rows, len(near))


def solve(rows, n):
    """Return one solution and the number of free bits over the binary field."""
    basis = {}
    for mask, bit in rows:
        while mask:
            i = mask.bit_length()-1
            if i not in basis:
                basis[i] = mask, bit
                break
            v, b = basis[i]
            mask ^= v
            bit ^= b
        if not mask and bit:
            raise ValueError("No compatible profile")
    answer = 0
    for i, (row, bit) in sorted(basis.items()):
        answer |= (bit ^ ((row & answer).bit_count() % 2)) << i
    return answer, n-len(basis)


def trace(near, profile, source, message, control=False):
    """Predict deviations from each opening product without using any opening."""
    n = len(near)
    k = [(profile >> i) & 1 for i in range(n)]
    past = [[0]*n for _ in range(4)]
    for t in range(1, (6 if n == 20 else 12)):
        a, b, c, d = past[-4:]
        column = []
        for i, contacts in enumerate(near):
            value = c[i] ^ k[i] ^ (int(i == source) & (message >> (t-1)))
            for j in contacts:
                value ^= d[i] ^ d[j]
                if not control:
                    value ^= (a[i]^b[i]^a[j]^b[j]) & (b[i]^c[i]^b[j]^c[j])
            column.append(value)
        past.append(column)
    return past[3:]


def catalogue(near, profile, source, home, control=False):
    readings = {}
    for message in range(32):
        rows = trace(near, profile, source, message, control)
        signature = tuple(row[home] for row in rows[7:12])
        if signature in readings:
            raise ValueError("Indistinguishable messages")
        readings[signature] = message
    return readings
