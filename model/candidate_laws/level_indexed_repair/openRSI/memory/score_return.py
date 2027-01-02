"""Open the completed trials only after checking the stopped predictions."""

from runpy import run_path
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
STOP = run_path(str(HERE / "late_return.py"))


def check():
    controls = STOP["controls"]()
    result = STOP["audit"]()
    reader = run_path(str(STOP["LATE"] / "read.py"))
    rows = reader["archive"]()
    extra = reader["crossings"]()
    assert len(extra) == 12 and not rows.keys() & extra.keys()
    rows.update(extra)
    labels = []
    for key, prediction in result.items():
        f, t, a, b = key
        _, words, _, _ = rows[f, 2 * (t - 25), a, b]
        assert all(words[u].startswith(v) for u, v in controls[key].items())
        group = reader["S"]["company"](words[35], 89)
        assert group[0] == 0 and prediction == (1 - group[44], 1 - group[88])
        order = STOP["P"]["ORDER"][35][:: -1 if f else 1]
        word = words[35]
        i = [k for k, code in enumerate(word) if code >= 251][88]
        assert word[i - 1] < 251
        payers = []
        while word[i] >= 251:
            payers.append(order[word[i] - 251])
            i += 1
        assert payers == ([28] if a else order)
        labels.append([f, t, a, b, bool(1 - group[88])])
    compact = json.dumps(labels, separators=(",", ":")).encode()
    print("Independent comparison", sha256(compact).hexdigest())
    assert (
        sha256(compact).hexdigest()
        == "01102fcca6a36fa17adc6afb0af560a7d259878951a07fab6bd78972a5c390a6"
    )
    print(
        "Predictions from the truncated books verified on",
        len(result),
        "completed trials",
    )


if __name__ == "__main__":
    check()
