"""Retrospective replication. Reuse the exact same predictors on different histories."""

import json
from ...unison_reply import packet
from ..belt import mail_runs, runs
from . import meeting


def report():
    rows = [dict(key=key, **meeting.trial(*arm)) for key, arm in mail_runs.load()]
    return dict(
        receipt=packet.digest(mail_runs.BOOK),
        arms=len(rows),
        joint=meeting.likelihood(rows),
        by_hand={h: meeting.likelihood(rows, [h]) for h in ("D", "V")},
        by_q={
            str(q): meeting.likelihood([r for r in rows if r["q"] == q])
            for q in runs.POL
        },
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
