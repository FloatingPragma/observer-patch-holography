"""Read only signed paired load comparisons. No sampler or detector imports."""

import base64
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path
import zlib

import numpy as np

ROOT = Path(__file__).resolve().parent


def check(ok):
    if not ok:
        raise ValueError("contact or load identity failed")


def decode(receipt):
    peers = receipt["partners"]
    n = len(peers)
    passes = receipt["passes"]
    ranks = receipt["ballots"]
    check(sorted(ranks) == list(range(n)) and passes > 0)
    data = zlib.decompress(base64.b64decode(receipt["records"], validate=True))
    check(sha256(data).hexdigest() == receipt["records_sha256"])
    codes = np.frombuffer(data, np.uint8).reshape(n, 3 * passes).astype(int)
    before = codes // 27
    after = codes // 3 % 3
    check(codes.max() <= 80 and np.array_equal(before[:, 1:], after[:, :-1]))
    loads = np.column_stack([before[:, 0], after[:, 2::3]]).T
    check(loads[0].tolist() == receipt["initial_loads"])
    check(loads[-1].tolist() == receipt["final_loads"])
    flags = (loads.min(axis=1) == 0).astype(int) + 2 * (loads.max(axis=1) == 2)
    check(
        flags.tolist() == receipt["stop_flags"]
        and np.all(flags[:-1] == 3)
        and flags[-1] != 3
    )
    check(np.ptp(loads.sum(axis=1)) == 0)
    for i, row in enumerate(peers):
        check(len(set(row)) == len(row) == 3 and i not in row)
        check(all(i in peers[j] for j in row))
        check(sorted(row, key=ranks.__getitem__, reverse=True) == row)
    pairs = [(i, j) for i, row in enumerate(peers) for j in row if i < j]
    pairs.sort(
        key=lambda e: sorted((ranks[e[0]], ranks[e[1]]), reverse=True), reverse=True
    )
    # One signed split per contact. Both local counts come from the joined slots.
    seen = [0] * n
    residual = np.empty((passes, len(pairs)), dtype=np.int8)
    strict = 0
    for k, (i, j) in enumerate(pairs):
        check(peers[i][seen[i]] == j and peers[j][seen[j]] == i)
        home = codes[i, seen[i] :: 3]
        peer = codes[j, seen[j] :: 3]
        seen[i] += 1
        seen[j] += 1
        a, b, x, y = (home // divisor % 3 for divisor in (27, 9, 3, 1))
        check(np.array_equal(peer, 27 * b + 9 * a + 3 * y + x))
        check(np.array_equal(a + b, x + y) and np.all(abs(x - y) <= 1))
        residual[:, k] = x - y
        strict += int(np.count_nonzero(abs(a - b) == 2))
    check(strict == receipt["strict_repairs"])
    return loads - 1, pairs, residual


def counts_from_home_zero(peers):
    count = [-1] * len(peers)
    count[0] = 0
    queue = [0]
    for i in queue:
        for j in peers[i]:
            if count[j] == -1:
                count[j] = count[i] + 1
                queue.append(j)
    check(min(count) == 0)
    return np.array(count)


def backwards(f, pairs):
    """Apply the adjoint to a statistic, retaining coefficients of recorded splits."""
    g = f.copy()
    weights = np.empty(len(pairs))
    for k in reversed(range(len(pairs))):
        i, j = pairs[k]
        weights[k] = (g[i] - g[j]) / 2
        g[i] = g[j] = (g[i] + g[j]) / 2
    return g, weights


def comparison(f, horizon, loads, pairs, residual):
    variation = sum((f[i] - f[j]) ** 2 for i, j in pairs)
    reading = loads @ f
    dual, weights = backwards(f, pairs)
    forecast = loads[:-1] @ dual
    innovation = residual @ weights
    np.testing.assert_allclose(reading[1:], forecast + innovation, atol=1e-12, rtol=0)
    loss = float(f @ f - dual @ dual)
    check(abs(loss - 2 * (weights @ weights)) < 1e-12)
    check(variation / 18 - 1e-12 <= loss <= 2 * variation + 1e-12)
    # A fixed-horizon bound uses all possible odd splits. It does not fit a variance.
    proxy = float(weights @ weights)
    for _ in range(1, horizon):
        dual, weights = backwards(dual, pairs)
        proxy += float(weights @ weights)
    check(abs(2 * proxy - (f @ f - dual @ dual)) < 1e-11)
    total = float(proxy + (f - dual) @ (f - dual))
    check(total <= horizon * variation + 1e-11)
    return dict(
        variation_squared=float(variation),
        first_pass_adjoint_energy_loss=loss,
        observed_opening=float(reading[0]),
        observed_at_horizon=float(reading[horizon]),
        observed_at_stop=float(reading[-1]),
        observed_largest_prefix_change=float(
            max(abs(reading[: horizon + 1] - reading[0]))
        ),
        all_active_passes_max_identity_error=float(
            max(abs(reading[1:] - forecast - innovation))
        ),
        all_active_passes_innovation_rms=float(np.mean(innovation**2) ** 0.5),
        horizon_initial_condition_and_coin_proxy=total,
        uniform_prefix_95_bound=sqrt(2 * horizon * variation * log(40 * horizon)),
    )


def audit(level):
    raw = (ROOT / "records" / str(level) / "home.json").read_bytes()
    receipt = json.loads(raw)
    loads, pairs, residual = decode(receipt)
    r = counts_from_home_zero(receipt["partners"])
    horizon = int(max(r))
    check(horizon < len(loads))
    smooth = (r - r.mean()) / np.linalg.norm(r - r.mean())
    local = np.zeros(len(r))
    local[0] = 1
    check(np.all(loads.sum(axis=1) == loads[0].sum()))
    return dict(
        level=level,
        home_json_sha256=sha256(raw).hexdigest(),
        homes=len(r),
        seed_label=receipt["seed"],
        passes=len(loads) - 1,
        comparisons=len(pairs) * (len(loads) - 1),
        strict=receipt["strict_repairs"],
        observed_odd_splits=int(np.count_nonzero(residual)),
        observed_signed_split_sum=int(residual.sum()),
        observed_opening_and_final_total=int(loads[0].sum() + len(r)),
        horizon_passes=horizon,
        smooth=comparison(smooth, horizon, loads, pairs, residual),
        local_control=comparison(local, horizon, loads, pairs, residual),
    )


if __name__ == "__main__":
    result = [audit(level) for level in range(4)]
    output = json.dumps(result, indent=2, allow_nan=False) + "\n"
    path = ROOT / "native_load.json"
    if not path.exists() or output != path.read_text():
        path.write_text(output)
    print(output)
