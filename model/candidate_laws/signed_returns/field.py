"""Forecast delivered field readings and test conservation before the edge."""

from collections import Counter


def check_field(adj, d, keep):
    """Use only received entries to test each complete star and relay triple."""
    sink = len(adj) - 1
    counts = Counter()
    for u in range(sink):
        if u % 2:
            leaves = adj[u]
            if sink in leaves:
                continue
            histories = [d[v, u] for v in leaves]
            replies = [d[u, v] for v in leaves]
            before = (0, 0, 0)
            for k, raw in enumerate(zip(*histories)):
                qs = [q for _, _, q in raw]
                if not all(len(z) > k for z in replies):
                    counts["unsent_balance"] += 1
                    continue
                new = [z[k][2] for z in replies]
                assert sum(new) == 0
                for i, j in ((0, 1), (1, 2), (2, 0)):
                    assert new[i] - new[j] == qs[i] - qs[j] + int(keep) * (
                        before[i] - before[j]
                    )
                    counts["edges"] += 1
                before = new
            continue
        relays = [v for v in adj[u] if v != sink]
        if not relays:
            continue
        shown = [d[u, v] for v in relays]
        common = min(map(len, shown))
        for t in range(common):
            assert len({z[t][2] for z in shown}) == 1
        counts["missing_copy"] += max(map(len, shown)) - common
        if len(relays) < 3 or any(sink in adj[v] for v in relays):
            assert common <= 1
            continue
        peers = [d[w, v] for v in relays for w in adj[v] if w != u]
        assert len(peers) == 6
        for t in range(common):
            if any(len(z) <= t for z in peers):
                counts["star_incomplete"] += 1
                assert common == t + 1
                continue
            last = shown[0][max(t - 1, 0)][2]
            here = shown[0][t][2]
            avg = (3 * here + sum(z[t][2] for z in peers)) / 9
            wave = avg + here - last
            guess = wave if keep else avg
            if common <= t + 1:
                counts["next_unavailable"] += 1
                continue
            assert shown[0][t + 1][2] == guess
            counts["forecast"] += 1
            counts["nonzero"] += guess != 0
            counts["distinguish"] += wave != avg
            # Also check the first-order divergence against independent replies.
            assert 3 * (here - guess) == sum(d[v, u][t][2] for v in relays)
    return dict(counts)


def support(root, adj, d, radius):
    """Compute energy only if all sites in the growing support delivered."""
    reach = {root}
    moments = []
    for n in range(radius):
        if any(len(d[u, v]) <= n or len(d[v, u]) <= n for u in reach for v in adj[u]):
            break
        q = {u: d[u, adj[u][0]][n][2] for u in reach}
        norm = sum(x * x for x in q.values())
        relays = {v for u in reach for v in adj[u]}
        edges = [(u, v) for v in relays for u in adj[v]]
        if any(len(d[v, u]) <= n for u, v in edges):
            break
        current = {(u, v): d[v, u][n][2] for u, v in edges}
        norm_x = sum(x * x for x in current.values()) / 3
        cross = sum(q.get(u, 0) * x for (u, _), x in current.items()) / 3
        # Here x is already updated, q is not. Hence the minus sign.
        assert norm + norm_x - cross == 1
        moments.append(str(norm + norm_x - cross))
        reach.update(u for u, v in edges)
    return len(moments)
