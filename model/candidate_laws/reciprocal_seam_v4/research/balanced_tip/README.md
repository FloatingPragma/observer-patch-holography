# Which changes of the electric field leave the price alone?

**The same charged signal survives a change of all six fields when
the changes enter at R.** Move the intervention one holder toward
the tip and the forecast fails. The price belongs to the charge
together with its local apparatus.

At count 308 the two far receivers measure the following differences
from their blanks. A [separate exterior probe](PROBE.md) weighs the
charge in units of one positive colour. The price is work in phase
units divided by the resolved excess or deficit.

| Far receiver | Excess or deficit | Charge per excess or deficit | Price |
| --- | ---: | ---: | ---: |
| Left, extra lower | .992786 to .994145 | −3.023 to −2.975 | .039954 to .041207 |
| Right, vacancy | .992797 to .994156 | +2.974 to +3.021 | .039909 to .041161 |

Both work intervals contain the middle clock reading near .0405622
from the [guide without these branches](../matched_supply/ARRIVAL.md).
An explanation by the main field alone fails even in sign on the
left. The two far observers can check this directly.

| Receiver | Main electric work | Two auxiliary links | Contact exchange |
| --- | ---: | ---: | ---: |
| Left | −.013079 to −.013057 | .052207 to .052367 | .000507 to .001685 |
| Right | .091378 to .091526 | −.052298 to −.052230 | .000492 to .001671 |

An independent [extra exposure](EXPOSURE.md) at the far contact
reproduces the total work on both sides. During flight the middle
contact gives a negative response. Including half of each adjacent
bridge gives zero within the measured uncertainty.

## What did the observers change?

* **1 · Substrate.** Keep the [joined guide](../matched_supply/JOINED.md),
  the paid backbone and the six active lowers. Replace each tip branch
  by the tree below. A second ordinary lower moves whenever that tip
  changes. This is a separate construction. Its signed joint operations
  and simultaneous release are supplied.
* **2a · Observer measurements.** Prepare one whole transfer at zero
  field. Use the same near filters and all refusal records as for the
  [arrival experiment](../matched_supply/arrival.py). Compare against
  a blank. From left to right set the six biases to (1, −2, 0, 3, 1, −1)
  at release and (−2, 1, 3, −1, 0, 2) at count 73. Both ends read
  at count 308. Use matched local counters starting at release.
* **2b · Shared records.** Compare preparation, reciprocal link reports,
  boundary choices, stop records and outcomes. Separate copies give
  the two occupations, switch work, contact signs and charge. The
  [forecast](plan.py) takes the two middle readings from the original
  zero-bias trials. The end banks on this apparatus are held out.

## Why one port is special

Orient a path H → T → Q → R → S from home through the tip. When
T is occupied, Q holds a lower and S is empty. Otherwise S holds
the lower. R is empty. Attach three held colours in series at R
on A. On B attach a lower at R and a chain of three colours at
each of T, Q and S. Each holder needs at most three gateways.
Compared with the ordinary branches, this adds six holders per A
and ten per B, 48 overall, in addition to the 85 backbone supply
holders of this joined booking. The probes use separate bookings.

Write n for tip occupancy on A and vacancy on B. Reverse all four
field signs on B. In this convention let a,b,c,d be the respective
exterior readings at T,Q,R,S with their opposite total at H.
For each holder subtract the outward sum from its charge. Solving
inward from S gives the four link readings

    (a+b+c+d+3n, b+c+d, c+d−3n, d+3−3n).

A change of tip occupation writes the main link and moves the extra
lower between S and Q. Two ordinary exchanges through R suffice
when R is empty. Use the signed comparison of the active seats with
this simultaneous extra permutation. All accessory states are fixed
by the tip word. On a superposition retain them coherently and
recombine them in a sign comparison. A permanent copy of their
position could distinguish the arms.

The [tree calculation](contact.py) includes the held chains. Their
cost cancels between n = 0 and n = 1. The change in the sum of
squares on the four links is

    9 + 6(a+b−d).

This gives the zero-bias price precisely for a+b = d. In particular
any bias c at R works. At that port alone a change x → y costs
3(y²−x²) on every word. The two switches cost 48 and 9 squared
field units respectively on each preparation. Their loaded-minus-blank
work vanishes. The change of exterior preserves each word and its
phase by construction. The price includes the internal links.
Preparing the external driver and resetting the meters lie outside
this work account.

The unchanged off-diagonal entries and the common shift prove
equality of every guide comparison lifted with these records through
any sequence of such R settings. Common shifts are relative to one
fixed boundary history. Coherent comparisons of different settings
must keep their phases. The [tests](test_balance.py) check all 924
words and 3,528 exchange pairs at both settings, including the
two-transfer sector. They check the exchange coincidence detector
on the same apparatus. The [moving colour test](PROBE.md) includes
a coherent change.

For a narrower resource question require the original tip write
of three units and extra distinct links with one odd field change
each. A single main link responds to its bias. Two changed squares
give an even difference, so they cannot reproduce nine. The three
changed links here attain the bound for rejection of the R bias
in this class. [Lean](Reading.lean) checks the scalar price,
switch and parity identities. This argument places no lower bound
on ancillary holders or control costs.

## Receiver tests

Let g be the gain, m the middle estimate and q the predicted
fraction at the far contact. In the lower mode the tip to home
amplitude ratio is u = 1−m/g. The tip excess is q u²/(1+u²)
and the work is mq. Use the measured intervals and the
[flight uncertainty](../matched_supply/ARRIVAL.md). The tip
fraction exceeds .47 here, so its share of the 10⁻⁷ numerical
margin covers the residual filter amplitude below 10⁻⁹.

The [meter](read.py) uses 64 million simulated trials per setting.
For K differences of independent weighted binary banks use radius
√(log(2K/.01) Σwᵢ²/N)+10⁻⁸. Use K = 40 for the tip and four
work comparisons on each of eight ends, K = 8 for the switches
and K = 8 with span two for total occupations. The first work
meter reads the odd exchange flag with weight 2g. The remaining
meters distinguish the two sharp readings of each changing link.
Weight the click by its measured change of square in calibrated
units. For total work add the signed terms before bounding the
sum. Take the extreme endpoints over the [neutral and colour
calibrations](../open_guide/balance.py). Each calibration and
count family has risk .01. Add risks across families.

For changes applied to T or Q instead, the left arrival lies
below .014. These two alternatives give identical guide dynamics.
Their common switch bills distinguish them. For changes at S
the left arrival falls below .005. All three controls miss both
far work and occupation forecasts. This tests where the bias enters.
It leaves the signed frame, the joint motion of the accessory,
the physical clock scale and electron identification open.

## Replay

From the repository root with the model test environment run

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.balanced_tip
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.research.balanced_tip
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/balanced_tip/Reading.lean
```

The [replay](__main__.py) emits the forecasts, settings, counts,
prices and controls. The registered v4 law and grades are unchanged.
