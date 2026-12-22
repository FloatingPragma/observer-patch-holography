"""Compare the fixed forecasts with the next word at the second home."""

import json

import numpy as np

from . import last, last_runs, turn


def report():
    out = {}
    for key, p, arms in last_runs.load():
        a = p["a"]
        row = dict(a=a, b=p["b"], eligible=p["eligible"], sign=p["sign"])
        out[key] = row
        reply = turn.readings(*arms["reply"])
        for label, arm in arms.items():
            z = turn.readings(*arm)
            if label == "thread":
                for field, x in z.items():
                    np.testing.assert_array_equal(x[0], reply[field][0])
                if len(z["lab"]) != 1 and len(reply["lab"]) != 1:
                    for field in ("lo", "hi"):
                        np.testing.assert_array_equal(z[field][1], reply[field][1])
            result = last.score(p, *arm)
            result["writes"] = len(z["lab"])
            expected = p["thread" if label == "thread" else "predicted"]
            if expected is None or not result["available"]:
                if len(z["lab"]) < 2 and len(reply["lab"]) != 1:
                    raise ValueError("different stop on first write")
                row[label] = result
                continue
            actual = z["lab"][1, a].tolist()
            if actual != expected:
                raise ValueError("missed appointment")
            result["visits"] = actual
            if actual[0] == p["b"] and (
                result["partner_changed"] or result["transfer"]
            ):
                raise ValueError("inconsistent first contact")
            row[label] = result
    return out


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
