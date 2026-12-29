"""Close the two receipts under local predecessors and matched issues only."""

from collections import Counter, defaultdict, deque


def prefixes(books, roster, receiver, region=None):
    """Ask each payer only up to the occurrence requested by a receipt."""
    requests = deque()
    paid, received = Counter(), Counter()
    end = defaultdict(int)

    def take(site):
        word = books[site][end[site]]
        end[site] += 1
        if word < 3:
            paid[site, roster[str(site)][0][word]] += 1
        else:
            edge = (roster[str(site)][1][word - 3], site)
            received[edge] += 1
            requests.append((edge, received[edge]))

    assert len(books[receiver]) >= 2 and min(books[receiver][:2]) >= 3
    take(receiver)
    take(receiver)
    while requests:
        edge, occurrence = requests.popleft()
        if region is not None and edge[0] not in region:
            continue
        while paid[edge] < occurrence:
            take(edge[0])
    return {i: books[i][:n] for i, n in end.items()}, paid, received


def balance(books, roster, receiver, prices, region=None):
    """Predict the sum of launch prices before consulting either grant or preparation."""
    words, paid, received = prefixes(books, roster, receiver, region)
    difference = Counter()
    for i, events in words.items():
        difference[i] = sum(1 if w < 3 else -1 for w in events)
    assert difference.pop(receiver) == -2
    sign = sum(prices.get(i, 0) * n for i, n in difference.items()) % 3
    return sign, difference, words, paid, received


def short_reading(books, roster, d, prices, near, positive, junction, negative, credit):
    """Five contacts and one conditional first entry on the return guide."""
    sign = balance(books, roster, d, prices, near)[0]
    assert credit in (0, 1, 3)
    if credit == 3:
        sign += int(books[positive][0] < 3)
    if credit == 1:
        first = books[junction][0]
        sign -= int(first >= 3 and roster[str(junction)][1][first - 3] == negative)
    return sign % 3


def verify(result, u, b, prep, donors):
    """With the opening disclosed, remove its one possible payment and locate both grants."""
    _, difference, words, paid, received = result
    after = difference.copy()
    sent, heard = paid.copy(), received.copy()
    if prep == u:
        if u in words:
            assert words[u][0] < 3 and sent[u, b]
            sent[u, b] -= 1
            after[u] -= 1
        if b in words:
            assert words[b][0] >= 3 and heard[u, b]
            heard[u, b] -= 1
            after[b] += 1
    assert sent == heard
    assert after == Counter(donors)
