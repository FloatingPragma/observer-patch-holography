# Free histories between two face questions

[Sampler](sample.py) · [Counts and histogram digest](sample.json)

Run `python -B -m model.candidate_laws.duet.openwave.face_clocks.sample`
from the repository root. This redraws the complete histogram and
checks the saved counts and SHA-256. Use `--write` to refresh the
receipt. In Python, `sample.verify()` returns the verified rows.
The digest covers the UTF-8 JSON list of rows encoded by
`sample.encode`, with compact separators and no trailing newline.

## Preparation and selection

Start with singles, no seam and six reserve halves per home except
seven each at 0 and 6. Put sign $s$ at 0 and the opposite at 1, 4,
15 and one more home, 16 in the near arm and 12 in the far arm.
Use $e_0$ at 0 and $e_4$ elsewhere. Condition on two recorded events.

1. The first fully approved question touching 0 or 6 moves the sign
   from 0 to 6 and leaves phase tag 4 at 0. All three work answers
   give the same rays. Before launch, questions without joint approval
   leave the sharp hands at 0 and 6 unchanged up to phase. Disjoint
   approvals cannot change any bill or take partners out of the upper sector.
2. The next question at 6 is face 5, shared by 0, 1, 5, 6 and 15.
   Take its choice and all five replies freely. No joint approval is
   required. Earlier questions excluding 6 cannot change the carried
   hand, any bill or the sharp readiness rates of these partners.

The draw estimates frequencies conditional on these selections.
Continue with ordinary proposals until the next question on face 5
with **any answers**, a refund to 0, or cancellation at 15 or 16.
There is no time cutoff. Only on a second face question can all five
observers compare counts between the same two meetings.

## Histogram

The receipt lists columns in order. Each row has a multiplicity
`count`, to be included in every total.

- `arm`, `sign`, `exit` identify the preparation and outcome.
  `F` means a second marker. Strings `0`, `15`, `16` identify losses.
- `start6` and `end6` are 6's answers at the markers, 1 for ready,
  0 for wait. The missing final answer on loss is −1.
- `veto` counts interior jointly approved load contacts between 6 and 16
  in the far arm, both settings included. These leave the bills unchanged
  at the reserve floor. Set it to zero in the near arm.
- `Q` and `T` count each observer's own questions and ready answers
  strictly between the markers. `C` counts interior questions shared
  with 6. All three sets of counters are −1 on loss.
- `first0`, `first6`, `first15` describe the respective observer's first
  interior question by adding 1 for participation by 0, 2 for 6 and 4
  for 15. The mask is zero on loss or if the observer has no interior question.
- Each `B` is a membership bit for the named home on 6's first question
  after the first marker, including a second marker or loss. Every
  launch has these bits.

## Implementation checks

Each of four panels has 65,536 launches. Philox uses the three seed
entries 202612220216, the far-arm bit and the negative-sign bit.
The checker verifies distinct keys. The sampler draws kind with the
law's weights and a uniform index and choice within kind. All three
kinds have 60 possible pairs. Reject only proposals disjoint from
the five observers. Enumeration of the 180 settings checks that all
integer changes before stopping must involve 6. The other hands
remain in the upper sector until exit. Turns within that sector
preserve the probability of each next answer. The sampler therefore
needs the full filtered hand only at 6, including its turn when an
approved contact holds the sign in place.

The first 12 retained histories per panel are also replayed from
the selected launch through the native comparison instrument.
Checks cover every actor's readiness probabilities to absolute
tolerance $10^{-12}$, the ray at 6 through survival, the stopping
question and the entire recorded row. Unused terminal detector
branches are summed out of the sample. The replay takes one positive
branch where the comparison instrument needs such an answer.
The four panels share no fitted hazard, predicted clock ratio or
prescribed number of successes.
