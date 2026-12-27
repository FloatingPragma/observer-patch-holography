"""Two chart readers. Neither has a screen, simulator or law argument."""


def dictionary(examples):
    replies = {}
    for incoming, sent in examples:
        if replies.setdefault(incoming, sent) != sent:
            raise ValueError("Incompatible reports")
    if len(replies) != 27:
        raise ValueError("Unobserved context")
    return replies


def match(sent, heard):
    """Compare columns of reports across releases. Return destination slots."""
    left = list(zip(*sent, strict=True))
    right = list(zip(*heard, strict=True))
    lookup = {values: i for i, values in enumerate(right)}
    if len(lookup) != len(right) or len(left) != len(right) or set(left) != set(right):
        raise ValueError("Unresolved pairing")
    pairs = tuple(lookup[values] for values in left)
    if any(pairs[j] != i for i, j in enumerate(pairs)):
        raise ValueError("Contacts are not reciprocal")
    return pairs


def parity(triples):
    return sum((sum(x != 0 for x in row) % 2) << h for h, row in enumerate(triples))


def action(columns, vector):
    answer = 0
    while vector:
        low = vector & -vector
        answer ^= columns[low.bit_length()-1]
        vector ^= low
    return answer


def response(matrices, inputs):
    """Predicted turns at the last entry in inputs, encoded as a bit set."""
    word = 0
    for matrix, u in zip(matrices, reversed(inputs)):
        word ^= action(matrix, u)
    return word


def solve(n, inputs, outputs):
    """Determine every column without assuming reciprocity or a neighbourhood."""
    basis = {}
    for x, y in zip(inputs, outputs, strict=True):
        while x:
            index = x.bit_length()-1
            if index not in basis:
                basis[index] = x, y
                break
            u, v = basis[index]
            x ^= u
            y ^= v
        if not x and y:
            raise ValueError("Inconsistent response")
    if len(basis) != n:
        raise ValueError("First inputs do not span")
    columns = []
    for j in range(n):
        x, y = basis[j]
        columns.append(y ^ action(columns, x ^ (1 << j)))
    return tuple(columns)


def recover(n, readings):
    matrices = []
    initial = [inputs[0] for inputs, _ in readings]
    for r in range(len(readings[0][1])):
        residual = [observed[r] ^ response(matrices, inputs[1:r+1])
                    for inputs, observed in readings]
        matrices.append(solve(n, initial, residual))
    return tuple(matrices)


def predict(first, mapping, replies, matrices, count):
    """Only the first incoming triples enter from a test booking."""
    arrivals = [first]
    inputs, turns = [], []
    for _ in range(count):
        inputs.append(parity(arrivals[-1]))
        turns.append(response(matrices, inputs))
        received = [None]*len(mapping)
        for h, row in enumerate(arrivals[-1]):
            for k, x in enumerate(replies[row]):
                received[mapping[3*h+k]] = x
        arrivals.append(tuple(zip(*[iter(received)]*3, strict=True)))
    return tuple(arrivals), tuple(turns)
