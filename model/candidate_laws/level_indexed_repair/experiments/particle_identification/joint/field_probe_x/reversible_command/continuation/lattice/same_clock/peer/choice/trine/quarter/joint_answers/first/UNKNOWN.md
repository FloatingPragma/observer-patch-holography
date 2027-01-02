# Three straight settings suffice when sign weights are unknown

**2a · A calibration from the [late-turn records](README.md).** Keep the five original split codes 1,2,5,6,7. Let the source choose any distribution on their **40** written instructions. Allow arbitrary bias and dependence of the signs. Use independent copies or repeat the same census. The junction can predict the turned notebook distribution from four histograms, including its ordinary straight test. It need never see the private instructions. Two extra settings in the class below cannot guarantee the prediction.

The calculation is retrospective. It uses the [original straight detector](../../README.md) and the new straight histories. The control to permute initial signs among pairs while keeping their splits in place is supplied. As in the [orientation test](../balance/ORIENTATIONS.md), we select the corresponding physical writer trials from an existing complete census. These settings were not jointly measured on a single ticket.

## What to count

Call the initial signs $a,b,c$ in pair order. Write $A,B,C$ for the three split signs, with minus meaning split. In the ordinary straight test, observing b first gives three possible cases. Here a lower-case sign is ±1.

| Condition | Straight signs in receipt order | Signs to predict after exchange |
|---|---|---|
| $b=+, a=+$ | $b,a,c$ | $b,a,c$ |
| $b=+, a=-$ | $b,a,cC$ | $b,a,cA$ |
| $b=-$ | $b,aA,c$ | $b,aABC,c$ |

This follows from the actual gate payments. The turned split bits are the parity of all three, the third and the first. The second pair has already delivered U before the choice and its split is unused. The signs specify the junction’s entire five entries, including which branch used V and which masks it returned.

Take three more **straight** histograms. Keep the signs in order of the original assignments by undoing the permutation after reading the incoming doors.

| Exchange initial signs | Select V only at | Report in original order |
|---|---:|---|
| 1 and 2 | 2 | $aB,b,c$ |
| 1 and 3 | 3 | $aC,b,c$ |
| 1 and 3 | 1 | $a,b,cA$ |

Keep the first case from the ordinary test. Use the last extra histogram for the second case. For $b=-$, take the ordinary histogram, **add** the first extra and **subtract** the second, putting b first in each. The signed sum gives a nonnegative distribution for exact populations on this domain. For finite sample estimates, errors in counts propagate through the same sums. The exact statement uses frequencies of a common distribution.

The reason is $ABC=A+B-C$ on every admitted split. At fixed b and c, the indicator that $aABC$ equals a given sign is the corresponding indicator for $aA$ plus that for $aB$ minus that for $aC$. This identity also holds on split 0. The [checker](unknown.py) reproduces each output on all 40 point masses and the eight at split 0 on each mount. Linearity extends the result to every mixture without a prior on the tickets.

## Why two extra settings can fail

Allow any two fixed direct straight questions, each choosing U or V at each pair, with any permutation of the three initial signs. The junction reads the three signs with door labels. There are 34 different tables after undoing permutations. Each table supplies the indicator rows of the measured outcomes across the 40 instructions. Add the ordinary straight test. For all **595** unordered pairs with replacement at least one indicator of the turned book is outside this row span, by exact elimination. There is then a signed change of weights invisible to every given histogram but visible to the target. Since the constant row is present, the positive and negative parts have equal mass. Normalizing each gives two indistinguishable sources with different predictions. This excludes even nonlinear rules on these histograms.

* **No permutation.** Use only split 1 or only split 5. Keep a positive and b,c independently fair. The ordinary straight test and all eight direct straight questions agree. The turned histograms differ by 1/2 in total variation.
* **Allow every split.** Count each split equally. Set $a=ABC$ or $a=-ABC$, with b,c independently fair. Even all 34 straight controls and the ordinary straight test now agree. On the negative-first branch the turned second sign is certain and opposite, giving distance 1/2. The earlier one-extra-setting correction also has limits. With positive product and equal orientations, mix 0 and 6 equally or 2 and 4 equally. The ordinary and setting 3 histograms agree, while the turned distributions differ by 1/2.

This result removes a sign-weight premise for the prediction. It supplies no natural preparation law, physical elapsed time or quantum state for arbitrary weights. Run `python3 -IBS unknown.py` after the [payment replay](read.py).
