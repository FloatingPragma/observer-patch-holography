"""Check a saved count table against a fresh seeded simulation.

At large sample sizes NumPy's binomial and multinomial draws can depend
on last-place rounding in the math library. Keep the deposited tables
intact. For a distinct, independently checked replay, bind both complete
tables, in order, with one SHA-256. The second draws here were reproduced
on macOS arm64 with NumPy 2.3.5. No field gets a general error allowance.
A new pair needs the same detector tests on both sets of counts.
"""

from hashlib import sha256
import json


def check_draws(saved, fresh, pair_digest):
    def encode(data):
        return json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()

    if saved == fresh:
        return
    actual = sha256(encode([saved, fresh])).hexdigest()
    if actual != pair_digest:
        # Show both records to pytest and the repository’s replay classifier.
        assert fresh == saved, "Unverified count replay. Check the detector bounds."
