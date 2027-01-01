# Two decay rates on one observer’s clock

**2a and 2b · Level-indexed repair v0.1, driven optical experiment.** Every 14 receipts, observer **33358336** can read two numbers between zero and two. One loses its correlation with its past faster than the other. A prediction made before a longer run gives the following normalized correlations, recovered exactly from the observer’s own book on both bounded Level 202 mountings.

| Reading | After 14 receipts | After 28 receipts, predicted | After 28 receipts, measured |
|---|---:|---:|---:|
| First number A | 7/16 | 49/256 | 49/256 |
| Second number B | 1/16 | 1/256 | 1/256 |

The test covers all **2,304** ordered pairs of commands and starting reports per mounting. A classical diffusion process gives the same predictions. The source of the decay matters here. We supply the drive, the relative weights of the choices and the procedure that restores the laboratory clock. Neither a physical second nor a particle energy follows.

[Initial prediction](PLAN.md) · [Later comparison](HOLDOUT.md) · [Observer books](same_clock/later.json.gz) · [Exact reader](same_clock/held.py) · [One-block control](SINGLE.md)

[Changing the neighbours’ roles](same_clock/ROTATION.md) lets N predict which neighbours receive extra payments even when the grants are uneven or correlated. The comparison also shows exactly how a full turn can escape both endpoint readings.

With [N and W registered](same_clock/peer/README.md), W recovers both readings through a fixed inquiry and forecasts a later payment that Z checks on its own local book. The two correlations survive a change in the number of N receipts per command.

In a [second experiment](same_clock/half_step/README.md) the correlations of A and B stay fixed while the correlation of their sum quadruples. That comparison tests whether N can interpret both decays using the same shorter interval.

## How N reads the two numbers

Use the [four workers and six buyers](../README.md) after the seventh payment on the measured optical flight. N is 33358336. Its neighbours W, P and Z are 32670721, 33363969 and 33358343. Hold the six buyers passive. Supply one grant at a time. Only the one worker with a surplus pays, continuing until a buyer receives it. The buyer keeps that receipt. The reported counts begin at the commissioned cut on each mounting.

N reads only its own ordered issues and receipts. Six successive grants at N give twelve local entries including three receipts. They identify each of the 54 recurring settings of this apparatus and return it to the same setting. A block begins with one grant at a donor of choice, followed by those six N grants. The [calibration](check.py) uses the deposited local words and the registered contacts. From a known setting none of the four possible new words is a prefix of another. N can therefore read and delimit a continuous series without seeing the donor list.

Write the [decoded residues](../SECTORS.md) as (a,b) modulo (18,3). A is a reduced modulo 3, and B is b. A new block adds the following measured increments.

| Donor | N | W | P | Z |
|---|---:|---:|---:|---:|
| Change of a | 3 | 1 | 1 | 7 |
| Change of b | 0 | 1 | −1 | 0 |

The [first run](records.json.gz) covers every starting setting and ordered choice d,e. Make three successive blocks using d,e,e. The [reader](replay.py) recovers every choice from the uninterrupted N book and independently matches **52,506** payments on each mounting. The pair of mounts repeats the same test with different collars and service orders.

**Active control.** Change d from W to P after preparation, keeping e fixed. In **216/216** comparisons the first count a stays exactly the same while b advances one place modulo three. The [comparison](modes.py) pairs the outputs of two permutations. Their relative permutation reverses when the roles are exchanged and its third power is identity. This tests a shift at fixed first reading. Both readings are available together, and the shift follows from the changed grant. It does not establish interference between alternatives of the first count.

## Calibrating a count that survives a change of donor

One three-block interval costs 21 buyer receipts. N’s raw receipts range from 9 to 13. To transfer the initial calibration of two buyer receipts per N receipt, give each leaf’s decoded offsets 0,1,2 the respective values 0,2,1 and call their sum H. For an interval between worker clearances let R count N receipts and D the total new buyer receipts. Then

    D = 2R + H(start) − H(end).

Every issue from a leaf to N raises H by two. Every issue from a leaf to a buyer lowers H by one. These are all changes. The reader checks this identity separately on all 2,592 blocks and 864 combined intervals per mounting using the endpoints and the buyers’ books. On the combined intervals twice the raw count and the opposite sign of the correction each fail **every** time by parity. The closed tour visits every setting. Summing around it forces the coefficient two for any exact, linear receipt rule with a bounded endpoint correction. Subtracting two such rules then fixes the correction up to an additive constant on the connected set.

**The correction is not a positive Euclidean field.** At each combined interval H changes parity since 21 is odd. The parity sign has lag-one product −1. Even taking larger fixed multiples of this interval fails to make H a reflection-even observable of the positive transfer. [Exact classification](MODES.md)

## Fixing the interval at 14 receipts

Start aligned and apply one W grant. N records its lifetime credit two. H is now one. The nine settings at H=1 give all nine (A,B) exactly once. After each three-block command, the laboratory uses N’s measured words at funded boundaries to choose a further **seven grants**. Its options are seven N, four N then three W, or one N then six W. These add 3,15 or 9 to a and leave b unchanged. All preserve (A,B). Exactly one restores H=1. The [finite check](same_clock/replay.py) tries them all at each intermediate setting. The buyer amount is now 28, so N gets exactly 14 receipts. The controller is part of this experimental preparation.

Independently, give a reader just N’s uninterrupted book and the initial appointment. Ignore the controller’s cuts, choices and reports. From credit two, collect the words between every fourteenth new receipt. Even the trailing issues of the preceding interval are allowed in this reading. The first **seven** new receipts with intervening operations suffice to identify the next answer. The code checks all 240 resulting prefixes. Six receipts still leave ties. Even fourteen receipt slots with every intervening issue removed can leave ties.

The [short tour](same_clock/records.json.gz) covers 9 × 16 one-step cases with 11,289 payments. The [longer test](same_clock/later.json.gz) covers 9 × 16² two-step cases with 180,657 payments per mounting. The reader reconstructs all tickets from both participants’ local words and checks their digest. Each sequence of three answers at successive cuts occurs exactly as many times in the designated windows as predicted by multiplying the two transition counts. The final command is repeated from the start to complete the last window. Both tests are exhaustive comparisons of programmed alternatives. Relative frequencies on arbitrary stretches of the tour are not being treated as independent samples.

## What the two rates mean

Under independent uniform donor choices, the transfer on (A,B) is symmetric, stationary at uniform weight, and positive at both reflection planes for every lag. At one step the count out of 16 from x to y is

    1 + 2 [A(x)=A(y)] + [x=y].

This fixes both rates in the table. The measured products use the contrast 3 times the indicator of zero minus one, with variance two. The [proof and controls](MODES.md) cover every other contrast and identify exactly which joint answers pass.

A single undamped oscillation matched at lag one to correlation r gives 2r²−1 at lag two. Both predictions fail. A classical continuous-time diffusion fits both exactly. The two decay rates are dimensionless per controlled interval. [Two enclosing intervals in free traffic](../../../../../../collective_current/phase_transport/paired_clock/three_axes/OUTWARD.md) exclude using the same buyer count as elapsed time there. Inferring a quantum energy from them requires an additional connection to an independent frequency or energy reading. No continuation to real time has been used.

## Replay

Run the following from here with Python 3.11 or later. The four readers need only the standard library.

```sh
python3 -IBS check.py
python3 -IBS modes.py
python3 -IBS same_clock/replay.py
python3 -IBS same_clock/held.py
```

With the reference law dependencies and C compiler, run `python3 -IB acquire.py`, `python3 -IB same_clock/acquire.py` and `python3 -IB same_clock/run_later.py` to regenerate and compare the three deposited records.
