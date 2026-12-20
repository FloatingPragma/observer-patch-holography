"""Predict the second visit order from the ballot-zero home's first report."""

from ..chime import memory, sphere


def local(info, tape, h):
    """Project a verified delivery onto A. Rank zero identifies the reporter.

    At the first write A is every peer's last visit. The peer's output in
    A's own contact word is therefore the peer's closing load.
    """
    a = info["ballots"].index(0)
    peers = list(map(int, info["partners"][a]))
    words = sphere._codes(info)[a, :3].tolist()
    row = dict(a=a, ballot=0, peers=peers, load=None, after=[], close=[], sign=None)
    if words:
        slots = dict(zip(info["neighbors"][a], memory.chart(info)[2][a], strict=True))
        row.update(
            load=words[-1] // 3 % 3,
            after=[word % 3 for word in words],
            close=[
                float(tape["close"][0, slots[j]]) * (1 if a < j else -1) for j in peers
            ],
            sign=int(h[0, a]),
        )
    return row


def orders(peers, after, close):
    """A ended single. Another single has zero difference, a nonsingle no hand."""
    x = {j: (1 - n) * c for j, n, c in zip(peers, after, close, strict=True)}
    charged = {j for j, n in zip(peers, after, strict=True) if n != 1}

    def rank(cost):
        def score(j):
            return x[j] - cost if j in charged else 0

        return sorted(peers, key=score, reverse=True)

    return rank(1), rank(0), rank(0.5), x


def predict(row):
    """Select B without the sign. All forecasts are conditional on a next write."""
    if row["ballot"] != 0:
        raise ValueError("A must carry ballot zero")
    out = dict(
        a=row["a"],
        b=None,
        sign=row.get("sign"),
        plus=None,
        minus=None,
        thread=None,
        predicted=None,
        switch=False,
        eligible=False,
        opposite=False,
        one_pair=False,
        thread_first=False,
    )
    if row["load"] != 1:
        return out
    peers, after = row["peers"], row["after"]
    plus, minus, thread, x = orders(peers, after, row["close"])
    b = plus[0]
    switch = after[peers.index(b)] == 1 and minus[0] != b
    opposite = sorted(after) == [0, 1, 2]
    # The lower bounds require a separately guaranteed one-pair preparation.
    # Check only its local trigger here. No total enters the predictor.
    one_pair = opposite and min(x.values()) < 0 < max(x.values()) < 1
    sign = row.get("sign")
    out.update(
        b=b,
        plus=plus,
        minus=minus,
        thread=thread,
        predicted={1: plus, -1: minus, 0: thread}.get(sign),
        switch=switch,
        eligible=switch and sign in (-1, 1),
        opposite=opposite,
        one_pair=one_pair and sign in (-1, 1),
        thread_first=thread[0] == b,
    )
    return out


def score(prediction, info, tape, h):
    """Reveal only B's second-write contact with A after freezing the forecast."""
    a, b = prediction["a"], prediction["b"]
    if b is None or len(tape["lab"]) < 2:
        return dict(available=False)
    slot = tape["lab"][1, b].tolist().index(a)
    word = int(sphere._codes(info)[b, 3 + slot])
    before, partner, after = word // 27, word // 9 % 3, word // 3 % 3
    return dict(
        available=True,
        slot=slot,
        word=word,
        partner=partner,
        partner_changed=partner != 1,
        before=before,
        after=after,
        transfer=before == 1 and after != 1,
    )
