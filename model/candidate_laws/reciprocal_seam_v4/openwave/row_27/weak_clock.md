# Can all six holders exchange timed messages without losing the source?

**Each of the five pairs can send a fresh signal in both directions twice, with a guaranteed response even after an arbitrary history of earlier answers.** On the same runs the pooled colour measurements still separate all four sources and the reference. The two exchanges can be separated by any positive whole number of sweeps on the supplied release. A proper duration for a recorded tick remains a calibration.

[Calculated probabilities](weak_clock.json) · [Experiment](weak_clock.py) · [Independent trit and detector checks](test_weak_clock.py) · [Relative time and area](weak_area.md)

## 2a · One continuing history

Use the Level 4 guide 288–291–290–481–483–480 in that order. The [source comparison](../row_26/pair_ruler.md) specifies release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`, fixed exterior, equal-charge colours and the tracial reference I/729. Compare that reference to the outer, middle, inner and even inner marker changes at t=1/128. Each difference is t times a traceless operator R with trace norm at most one. Each unobserved layer preserves it. These are simulated follow-ups. There is no extension of a sealed journal.

Number the holders 0 to 5. Each counts continuing records including waits. At counts 0 and D start a sweep of A on 12,34 then B on 01,23,45. Allow any even D≥2. Use the ordinary visits in between. In each of these two sweeps apply the following procedure on **every active holder**, with no operation on waits.

1. At the start of the assigned visit privately choose a fresh fair sign a. Write Z=diag(1,0,−1). Supply a trit with colour distribution σₐ=(I+aZ)/3. Mix the stock with that trit by √(1−η) I + i b √η Swap, η=1/4096. Choose the direction b as a separate fair sign. Discard the auxiliary trit. Each holder uses its own settings. Neither setting is shared with the other holder before its answer.
2. Perform the registered half exchange with the partner. At the end each holder records y=±1 with measurement operators √[(I+yνZ)/2], ν=1/32. Both holders remain in use. Keep every answer, the settings and the wait records.
3. After the second sweep ask all six holders for their colours in a common random choice of the four [comparison bases](../row_26/one_visit.md). Compare neighbour matches. Repeat with fresh equivalent preparations. No tag choices or answers enter the selection of trials.

The trits, weak angles and measurements, repeatable launches and long observation windows are supplied apparatus. All timings below require the operations to fit in the matched records. This is a new instrument on the registered law. It can perturb the source. The [earlier two-port memory comparison](score_clock_link.md) protected the material by storing it while tags used its place.

### The signal is independent of the earlier history

Average over b. The map on one holder is (1−η) times the identity channel plus η times replacement by σₐ with the other holders' marginal retained. Changing a from − to + therefore changes the input to the contact by 2η Z/3 times the other marginal. This is true even with correlations or spectators. At the other end the mixed swap commutator makes no contribution to the Z mean because Z commutes with the change. If the transfer probability on sharp labels is p, the difference in the receiver's **positive-answer probability** is

    (ν/2) p (2η/3) Tr(Z²) = 2νηp/3.

The other holder's own simultaneous operation can be fixed. The sender's direction b must be averaged. Both directions on the registered contact give **1/393216**. No preceding arrangement of the histories changes this difference when conditioning on settings and answers before the fresh choices. There is no fresh-sign effect before the contact. Suppressing exchange gives zero. A π/6 control halves the difference. These controls change a gate solely for the comparison. An absolute error below 1/3145728 per hit probability separates the nominal registered difference from the half-strength alternative. This is a stringent detector specification. No achieved sample precision or single-shot decoding is claimed.

[Comparing the local and remote responses](weak_gains.md) also tests the angle without assuming equal signal gains, provided those gains are stable.

Keeping the sender direction distinguishes the coherent apparatus from a rare reset. On (1+3)/√2 with a positive tag, the two b choices give opposite Y means on colours 1 and 3. Their difference has magnitude 4√(η(1−η))/3, above .0208. The reset mixture would give zero contrast. At fixed a,b the local map on a matrix X is

    (1−η)X + η σₐ Tr X + i b √[η(1−η)] [σₐ,X].

It is injective. On traceless matrices the real part of every eigenvalue is 1−η, and trace is preserved. Each subsequent binary operation is also invertible as a linear map before normalization, since both effects have full rank. Thus two distinct inputs remain distinguishable in principle on **each** fixed history. Equality after normalization would imply proportional inputs and hence equal normalized inputs. This argument supplies neither a physical reversal nor a useful margin on every history. The explicit source margin below concerns pooled records.

### What the same trials still measure

Pool all settings and answers. Each trit channel is unital and can change the contrast R in trace norm by at most 2η. The unread question equals the average of conjugations by exp(±iαZ/2) with α=asin ν. Its cost is at most α²/2 by the integral Taylor remainder, since the trace norm of a double commutator with Z/2 is at most the original trace norm. The tracial blank stays fixed. There are 20 individual writes and 20 reads across the two sweeps. Intervening free turns preserve trace norm. The departure of the final contrast from R is bounded by

    e = 20[2η + (asin ν)²/2] < .01954.

The bound holds at any gap, including before the second round. Each final odd probability is 1−2 Pr(equal). As the deviation is traceless, its effect on an odd probability per unit t is at most e/2. Initially the first three links have slopes (1/12,0,0), (0,1/12,0), (0,0,1/6), (0,0,−1/6) on the four changed arms. Their smallest maximum coordinate difference, including the blank, is 1/12. Consequently the five preparations remain separated by more than .000249 in at least one **match probability** at t=1/128. An error below .00012 per match probability suffices to distinguish those predicted values.

The replay propagates all colour alternatives in blocks of equal counts. At D=2²⁰, the main odd slopes are .083113, .083072, .166057 and −.166057 respectively. The weak operations do change the profile. No stationary formula is applied to the perturbed endpoint. The [independent check](test_weak_clock.py) builds the local trit and contact matrices, tests the two-way effect as an operator and sums raw measurement outcomes on a short full run. The long-gap guarantee is analytic.

## 2b · What time comparison survives?

Assume in each preparation that the paired visit windows correspond to static intervals of widths u and v per count in one effective time chart on the shared history. Allow arbitrary epoch offsets. The settings must be fresh, the apparatus local and a receiver's answer final within its own window. Both directed causal influences in that same contact require overlap of the windows. With offset h of the second holder's first window relative to the first holder's,

    −v ≤ h ≤ u,        −v ≤ h + D(v−u) ≤ u.

Consequently (D−1)/(D+1) ≤ v/u ≤ (D+1)/(D−1). This uses neither an assigned one-way delay nor an observed global clock. The [area bound](weak_area.md) propagates the interval through all five links, even with initially different clock gains. At each holder separately, multiplying both the proper duration per count and the local lapse by the same positive factor leaves every assigned bin unchanged. A [second standard](weak_area.md#what-a-second-standard-would-fix) could constrain this freedom.

The matched appointments are a choice of experiment. The intervention test establishes causal contact within them. Transferring the timing to an undisturbed source requires a bound on clock and apparatus drift, including the effect of the measurements. A small change of colour probabilities alone does not bound that drift. Neither the elapsed seconds nor the magnitude or sign of a gravitational redshift has been measured here.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.weak_clock"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_weak_clock" "$m.test_weak_area"
~~~
