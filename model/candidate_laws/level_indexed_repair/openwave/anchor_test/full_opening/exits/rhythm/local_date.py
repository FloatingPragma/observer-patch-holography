"""Date the break from one signed book on the 1744 arrival panel (2a).

Retrospective check. The worker sees consecutive postings from this discharge,
knows the repeat or the two words, and starts early enough. Only the auditor
uses the run label, matched copy and launch index. The guarantee ends at 288.
A break alone identifies neither the cause nor a date on the donor's clock.
"""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "arrival.py"))
WORDS = {"--+-+-+-+-++--++", "+-++--++--+-+-+-"}


def alarm(signs, minimum=14):
    """After enough successful comparisons, ring at the first disagreement."""
    streak = 0
    for i in range(12, len(signs)):
        if signs[i] == signs[i - 12]:
            streak += 1
        elif streak >= minimum:
            return i + 1
        else:
            streak = 0
    return None


def check():
    data = decompress((HERE / "arrivals.json.gz").read_bytes())
    assert sha256(data).hexdigest() == (
        "d9f7f659e235ac9439826d438cdf6e37ce44acacdb2eec95c1a8d35df031e5e1"
    )
    for flip, _, runs in json.loads(data):
        totals = Counter()
        books = {}
        base = {}
        for (_, _, prep, cuts), (_, _, pages, _) in runs:
            if not any(cuts):
                base[prep] = pages
            for v in (32, 33):
                books[v, prep, cuts[0], cuts[1]] = bytes.fromhex(pages[str(v)])
                s = A["R"]["signs"](pages, v)
                reference = A["R"]["signs"](base[prep], v)
                date = A["first"](s, reference)
                totals[v, date is not None] += 1
                assert alarm(s[:288]) == date
                # Compare from posting 40 if the observer knows the offset.
                assert alarm(s[27:288], 0) == (date - 27 if date else None)
                # The same two suffixes work including startup. Earlier
                # windows cannot ring, even if the observer starts midway.
                hit = next((i for i in range(16, 289) if s[i - 16 : i] in WORDS), None)
                assert hit == date
                if (v, prep, cuts) in [(32, "", [0, 73]), (33, "B", [0, 74])]:
                    assert date == (150 if v == 32 else 170)
        assert totals == {
            (32, True): 24,
            (33, True): 6,
            (32, False): 15,
            (33, False): 33,
        }
        # Thirteen matching comparisons would admit this startup alarm.
        assert alarm(A["R"]["signs"](base[""], 33), 13) == 26
        # Any fixed rule on <=15 trailing signs must confuse these at 32.
        event = books[32, "", 0, 73][135:150]
        quiet = books[32, "A", 0, 0][15:30]
        assert [x >= 251 for x in event] == [x >= 251 for x in quiet]
        # On B then B at 33 the true break at 170 and quiet tail break
        # at 1130 agree even on contact labels, through the last quiet sign.
        late = books[33, "B", 0, 74]
        plain = books[33, "B", 0, 0]
        assert late[19:192] == plain[979:] and late[18] != plain[978]
        assert alarm(A["R"]["signs"](base["B"], 33)) == 1130
        print("Priority", flip, "local alarms and silences", dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
