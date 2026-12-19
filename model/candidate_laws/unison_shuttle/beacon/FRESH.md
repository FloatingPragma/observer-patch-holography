# A prediction before a new L3 sphere settled

**The distant detector comparison passed on a new start.**
The electric and loop readings both distinguish the timing
and sign of one transfer in the conditional field response.
The effect is resolved across many reporting homes. The
three local channels of receiver 0 alone do not resolve it.

[Fixed plan](FRESH_PLAN.md) · [Runner](fresh.py)
· [Manifest](fresh_l3/manifest.json) · [Receipts](fresh_l3/receipts.json)
· [All measurements and scores](fresh.json) · [Profile test](FRONT.md)

## 1 · What home 0 received

Start 1130007 was the first neutral nonempty opening from
1130001. On 1,280 homes the ordinary [Shuttle interaction](../law.py)
settled after **4,905 active writes and 183 strict repairs**,
leaving all loads at one. The [runner](../run.py) used the
pinned Collider kernel for every forward repair and compared
against the full second execution with another legal service
order. Both executions agree on transaction words, observed
orders, instruments, hands, versions and commitments.
There was no pulse, offer selection or intervention.

* The manifest SHA-256 is
  `b845571cee7f1889b1c576ad10a75997a2070d0c55967b01b115915b888b1f7b`.
  It includes the forecast, fitted curves and plan digests
  taken before running the sphere.
* Home 0 received the last report at 4952 and sealed at
  4953. Home 1279 received the last report at 4948 and
  sealed at 4949. Their common active survey SHA-256 is
  `266a4a6e114e9571da52308982c7e8c6d3007e3466abf447f20102203aab6f48`.
* One active origin label counts $\pi/(6\log 3)$ on that
  home's reference. Compare aligned labels as an assumption.
  The two sealed copies are a check on one history.

## 2a · A decision at write 2

The [selection rule](EARLY_PLAN.md) picked edge 166. At
their last contact on write 2, homes 664 and 688 recorded
loads $(1,2)\to(2,1)$. The double moved from 688 to 664.
The two corner addresses are 29 and 328. Neither was
chosen by inspecting the subsequent response.

Use the [same conditional predictor](BEACON.md) as before.
Each later measurement is withheld. The prediction uses
first opening differences and the measured transfers up
through the preceding close. Compare the real measurements
against the full response and four changes to that single
contribution. No simulated alternative supplies a target.
The comparison fixes all other drives. It cannot say what
the later movements would have been had the spare gone
the other way.

Here are the scores at delays 33–64 in the preselected
distant group, at least 12 screen steps from the source.
They give disagreement with each alternative in detector
standard errors, positive in favour of the full prediction.

| Instrument | Readings | Omitted | One write early | One write late | Reversed |
|---|---:|---:|---:|---:|---:|
| Electric opening means | 26,592 | 16.76 | 11.17 | 11.56 | 19.53 |
| Loop components | 37,632 | 34.00 | 26.98 | 26.44 | 41.37 |

Both methods clear the 4.89936 threshold on each contrast.
The recorded-drive residual power probabilities are 0.723 and
0.786 respectively. All 100 groups and windows have paired
numerical differences below $1.23\times10^{-7}$ in detector
error units. Both instruments also identify the selected
contribution at 2–3 screen steps in the earlier 17–32
window. Counts, error levels and power differ by window.
These times give resolution windows only.

The distant group also detects changing a different source
edge, 548 to 568 in address order. The test distinguishes
models given the actual drives. The distant sensors alone
have not localized an unknown source. The combined three
home 0 channels of either kind and all six individual
channels remain inconclusive by the planned rule.

## 2b · A spatial prediction

[The seven fitted profiles](FRONT.md) were frozen from three
other settlements. All six using a location improve on elapsed
time alone for the loop measurements. No comparison between
a straight chord and an arc is resolved, and the electric
power profiles are indistinguishable. No optical distance
or gravitational response follows yet. The second transfer
at label 34 provides a [clock comparison](AGING.md) on
different target labels.
