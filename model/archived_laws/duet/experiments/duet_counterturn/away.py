"""Retrospective comparison on signs that made at least one excursion."""

import numpy as np

from . import reader, release, score


def compare(followup):
    _, _, step = score.calibration(reader.read())
    book = reader.read(followup)
    missed = book.away_waits
    select = book.moves > 0
    if not followup:
        select[: release.COPIES] = False
    y = book.tags[1][select]

    def logp(counts):
        p = book.predict(book.phase(step, counts))[select]
        return score.log_score(np.where(y, p, 1 - p))

    actual = logp(book.ticks)
    return dict(
        moving=int(select.sum()),
        exposed=int(np.count_nonzero(missed[select].sum(axis=-1))),
        away_waits=int(missed[select].sum()),
        frozen=actual - logp(book.at_home),
        all_questions=actual - logp(book.questions),
        away_questions=actual - logp(book.ticks + missed),
        home_questions=actual - logp(book.questions - missed),
    )


if __name__ == "__main__":
    for followup in (False, True):
        print("follow-up" if followup else "initial", compare(followup))
