# An early branch tag predicts which counter can pay

A receiving observer, F, can distinguish two preparations of the same two-grant source **before either work counter receives anything**. With a fixed pair of guides, the order of F’s two receipts predicts which counter will pay its next job for one grant. Exchange the guides and the prediction reverses. When the source receives one or three grants instead, the same two early tags and the same individual job frequencies can accompany a different rate of *joint* payments. [Bilateral notebooks](books.json.gz) · [Reader](read.py) · [Replay](replay.json)

## 2a · What each observer reads

Give the common source S two grants. Its first opening sends one to the near station N and one to ring gate B. The other opening pays gate E and then N. N reports to F as soon as it can pay. A separately funded pilot P issues to F after the first source opportunity. F reads only the order of its two signed receipts. It receives N then P on the first preparation and P then N on the second. Moving the pilot before or after all source opportunities erases this distinction while preserving both downstream prices. The appointment is supplied. F measures an order on its own clock.

Each gate starts empty. Once F receives both reports it can pay back to N. A further grant at N lets its next two payments reach a spare receiver and then S. After S records N’s return, two more grants buy S a full door turn. Both gates receive one payment in that turn. Only a gate reached in the original release now has enough to pay. Both gates then run freely along the installed guides. F’s second receipt is an ancestor of every priced capture through matched sender and receiver entries. The comparison uses no synchronization between homes. [Source and guide setup](acquire.py) · [Addresses](guides.py)

The counters 32674310 and 32674330 have separate jobs and witnesses. Each records the signed ticket for its own job or the refusal when a one-grant bid falls short. Two grants buy either empty counter’s job. One buys it after a capture. On each preparation, four bid combinations exercise both counters on the same continuing copy per combination. Both guide settings use the same final inlet and job at each counter.

| Source preparation | F’s first two senders | Ordinary guides, job prices at the two counters | Exchanged guides |
| --- | --- | --- | --- |
| Two grants, N first | N, P | 1, 2 | 2, 1 |
| Two grants, E first | P, N | 2, 1 | 1, 2 |
| One grant, N first | N, P | 2, 2 | 2, 2 |
| Three grants, E first | P, N | 1, 1 | 1, 1 |

## What the coincidence distinguishes

Compare two equally weighted pairs of preparations: the top two rows, then the bottom two. Both have two source grants on average. Both give the same two F words equally often, and each counter individually can buy its job for one grant on exactly half of the shots. At a joint one-grant bid, **both jobs succeed on 0 of 2 preparations in the first pair and on 1 of 2 in the second**. The ratios of the double-success fraction to the product of the single-success fractions are 0 and 2. These are exact counts over the enrolled settings and chosen weights.

A finite explanation using a single fluctuating intensity, conditionally independent counters and two response probabilities that rise together must give a coincidence ratio of at least one when both marginals are positive. The [Lean inequality](Coincidence.lean) proves this by summing the nonnegative products of the changes in the two responses. The first comparison excludes that explanation. Ordinary routing accounts for it here: a paid gate selects an outlet, and both gates can pay when both receive a source grant. This distinction matters if the same counters are later used to test a proposed radiation source.

## What establishes provenance?

All 40 preparations reproduce the same bilateral books on bounded physical Level 202 collars of widths six and eight. With all three source openings, every source dose from zero through three and both guide settings, the observers get a further conditional reading. **When the genuine source pays and F’s return to N is recorded, the source dose equals one plus the number of discounted jobs.** One grant reached N. Every other original grant reached a different ring gate and produced one discount. Starting with B then E, two grants reach both gates but leave F without the near receipt. Applying the formula to that shot would give a wrong answer.

Diverting F’s return preserves its two early receipts and removes both discounts. Directly funding N and the selected gate on the same appointments, with no original issues from S, reproduces F’s tag and both job prices. S’s original paid entries distinguish that substitution. The installed pilot, guides, grants and appointments are part of the preparation. OW-08 still requires a conjugate disappearance and its radiation balance. The early tag measures source order; optical frequency, coherent field response and atomic line energies for OW-29 and OW-31 remain separate measurements.

Run `python3 -IBS read.py` to check the notebooks, prices, origin controls and causal links. Run `python -IB acquire.py` with the native dependencies to reproduce both collars and compare to the archive. Run `python3 -IBS cards.py` to verify the [replay](replay.json). With the repository's Lean dependencies installed, run `lake env lean /absolute/path/to/Coincidence.lean` from its Lean project.
