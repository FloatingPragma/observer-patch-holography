# Which product carries the charge? A test using return order alone

On the complete Level 1 sphere, observers 17 and 14 compare a double and a vacancy. Observers 32 and 70 compare the two products of a separate conversion. Each pair reports one bit. Did their stocks return in their original order? **Each pair sees the original order half the time. The two answers agree three times out of four.** This is an exact prediction on sharp links. Nobody needs to read a voltage, choose a neutral product or specify a charge unit to decode it.

Two winding settings give the magnitude of the difference between the products in units of their parent. It is one. With additive charge, the only possibility is that one product carries everything and the other carries zero. Testing the other two pairings of the same four stocks checks that conclusion even without assuming additivity in the decoder. All three rings give the same result.

[Design and extensions](DESIGN.md) · [Exact order probabilities and schedules](readings.json) · [Controls and reconstruction](measure.py) · [Sharp paths](walk.mjs) · [Independent checks](test_balance.py)

## What the observers do

The stations use adjacent pairs at ring positions 0–1 and 2–3. All the other positions start vacant. A fresh copy is used for each comparison.

| Released geometry | First pair | Second pair | Ring size |
| --- | --- | --- | ---: |
| Level 1, seed 2026120113 | 17, 14 | 32, 70 | 5 |
| Level 202, radius 7,904, seed 2026120202 | 1557806850, 1557806145 | 1557806147, 1557806144 | 10 |
| Same Level 202 aperture | 1557806862, 1557806863 | 1557806861, 1557806853 | 10 |

* The two gap settings use two copies of the parent. The second is converted beside a vacancy by the strict column. The two owners establish the material order before splitting. The replay includes both source orientations, both product orders and both private coin values, 24 terms in total. Every term has probability ¼ within its chosen orientation. No electric outcome is selected. Preparing the initial product order directly on the same wiring gives the same law of the two answers.
* A pair applies the [coherent half exchange](../../row_12/colour_transmission/README.md) $(I+iS)/\sqrt 2$, using the [ordinary exchange](../../../SPEC.md#electric-seams) $S$ including its signed shift. The observers book a fixed sequence of full swaps. Every material position returns to itself. The two slots in a pair make different net numbers of circuits. The observers undo their two half exchanges, then read the order. A plus sign means original order. No one copies an intermediate choice. The booking sequence is the order of events. No elapsed time is inferred.
* The link openings are common to the alternatives. The field is parked during this comparison. The sharp-path replay for a second preparation sums amplitudes across thirteen adjacent, equally weighted circulation values. The formation increment translates the entire packet. Reading its absolute electric value during the test would change the apparatus.
* This is a commissioned instrument on archived wiring. The Collider supplies the full exchange terms and the strict formation terms. The analysis combines the paths coherently. The archive contains no trials of this joint experiment. The eleven settings, controls and branch checks use 19,200 compiled exchanges.

## Two answers and one check

For a double $D$, vacancy $V$ and products $U,L$, let $d,u,l$ denote their responses measured relative to $V$. Compare $D,V$ against $U,L$. The two winding differences are one each. Double both for a second experiment. Write $R$ for the mean product of the first two signs, and $X_2,Y_2$ for the individual mean signs with doubled windings. Use

$$W=1+(X_2+Y_2)/2-2R.$$

| Preparation | First mean signs | First $R$ | Doubled mean signs | $W$ |
| --- | --- | ---: | --- | ---: |
| Sharp | 0, 0 | 1/2 | 0, 0 | 0 |
| Thirteen circulation values | 10/13, 10/13 | 10/13 | 7/13, 7/13 | 0 |
| Two equal halves, sharp | 0, 1 | 0 | 0, 1 | 3/2 |
| One quarter and three quarters, sharp | 0, 0 | 0 | 0, 0 | 1 |

In the last row the individual answers look exactly like the registered ones. Only the comparison of the two records separates the explanations. On sharp links the registered probabilities for $++,-+,+-,--$ are $3/8,1/8,1/8,3/8$. Equal halves give $1/2,1/2,0,0$. Quarters give four equal probabilities.

### Why a zero decides the comparison

Let $T(a)$ translate the electric record around the ring by $a$ in a fixed orientation. Translations add. They include their action on the full set of facing copies. In a closed permutation each token crosses every oriented edge its winding number of times, net. Its shift is proportional to its response. Interchanging the starting order of one pair therefore adds a common circulation $a$ equal, up to orientation, to its charge difference times its winding difference. The same holds for $b$ on the other pair. The swap shifts used by the splitters cancel for paths ending in the same order, up to a translation shared by all paths to that outcome.

In the basis tagged by the two initial exchange choices the four histories thus translate the links by $T(r+xa+yb)$, with $x,y$ each zero or one. At fixed translation phase the two inverse splitters act independently. A pair's probability of original order is the squared modulus of half the sum of the two path phases. Its mean sign is their cosine. Equivalently write $C(a)=(T(a)+T(-a))/2$. The two means are expectations of $C(a),C(b)$ and the product mean is the expectation of $C(a)C(b)$. The common shift $r$ cancels.

Since $2C(a)^2=I+C(2a)$, the reported $W$ is exactly the expectation of $(C(a)-C(b))^2$ on the common preparation. This is nonnegative. It vanishes exactly when the two operators act identically on the occupied support. In fact

$$2(C(a)-C(b))=T(-a)(T(a+b)-I)(T(a-b)-I).$$

For any nonzero shift, $T(h)-I$ is injective. An invariant nonzero normalizable vector would give a probability distribution on one seam invariant under translation by $h$. Disjoint consecutive half-open intervals of length $|h|$ would have equal probability and cover the real line. This is impossible. Thus $W=0$ forces $|a|=|b|$. The converse follows from symmetry. This argument needs nonperiodic, covariant translations without an extra path phase. It applies to mixed preparations by positivity. [Balance.lean](Balance.lean) verifies the scalar identity and the finite-support real-profile version by considering the last occupied point. The general covariance argument above is analytic.

A mean sign of one at a single winding likewise means zero difference since $2(I-C(a))=(T(a)-I)^*(T(a)-I)$. The first mean below one proves $d\ne0$. Here $a=d$ and $b=u-l$ up to orientation. Then $|d|=|u-l|$ together with $d=u+l$ yields the unordered pair $\{0,d\}$. [ParentGap.lean](ParentGap.lean) proves this implication over the reals and gives integer readings on any signed weak inventory.

### An independent check on the signs of the charges

The two gap settings alone are blind to reversing $d$ with $u,l$ held fixed. That matters if the double on the first pair has a different calibration from the parent that converted. On fresh preparations the observers therefore try both remaining pairings at unit winding differences. These settings use prepared representatives at different positions. They require a common response for the same letter in each placement. The double paired with the lower and the upper paired with vacancy return in their original orders with certainty. The other pairing fails. This identifies $d=l$, $u=0$ directly. Exchanging the product names exchanges the successful pairing. Reversing the double alone passes the gap test but fails both pairings. This last comparison varies the swap reader only. Reversing that one sign would contradict additive conservation in the strict conversion. The tests cannot determine a simultaneous reversal of all signs. The [facing electric records](../occupied_receivers/README.md) fix the common sign and raw scale.

## From one pair to any sharp comparison

Each weak stock, relative to an empty site, contributes zero or one parent unit. Every finite signed difference of such inventories is an integer in these units. If two cuts exhaust the parent, their signed values differ by at least one full unit. For an isolated pair without other changes, each cut receives zero or the whole unit. The word “half” refers to a sharp reading on one trial. Each side can average half over different trials.

The other settings test whether allowing the three colour letters could hide a half. Single-winding order tests give equal charges $c$ on all three. Use $W$ first on the differences $3c,l$, then on $4c,c-l$. Both give zero on both preparations. Thus $|3c|=|l|$ and $|4c|=|c-l|$. Together they fix $l=-3c$. Reversing the colour sign passes the first test and fails the second. This extension assumes neither trace balance nor equal colour responses at the outset. [Exact implication](Balance.lean)

For signed net counts of the three colours, lower and double, any sharp additive reading $q$ obeys

$$q/d=n_L+n_D-(n_1+n_2+n_3)/3.$$

[ClosedCuts.lean](ClosedCuts.lean) proves that the reading is whole exactly when the net number of colour stocks is divisible by three. It misses either signed half by **at least one sixth of a unit**. Two complementary cuts exhausting one unit differ by at least one third. The bound is attained by one and two thirds. An arbitrary region containing a single colour need not have whole charge.

To apply this to electric boundaries, each owner compares its outward sum with the same reference at the two observations. Under the [registered writes](../../../SPEC.md#electric-seams) the change in that sum equals the local charge change. Interior seams cancel, and each face step adds zero divergence. This proves the formula for **changes** even if an initial background is present. Absolute readings need the [balanced opening or a measured subtraction](../../row_01/CHARGE_SECTOR.md). An unaccounted half present on an initial link need not disappear. The [primary service census](../../row_01/PRIMARY_CHARGE_TRANSPORT.md) preserves the colour count at each owner. Booked swaps can transport a colour. A driven change needs the drive's own current record. The [two separated rims](../../row_01/README.md#can-two-separated-receivers-see-half-each) provide a direct resolved check on balanced preparations.

## Resolution and controls

On a sharp opening every nonzero shift is orthogonal to the opening. Then $W$ is 0 for matching magnitudes, 1 for unequal nonzero magnitudes and 3/2 if only one vanishes. Two zero signals are rejected by the nonzero-parent comparison. If each measured mean is known within $\delta$, the error of $W$ is at most $3\delta$. An error below 1/6 separates the cases at threshold 1/2. This is an instrument specification. The receipt contains exact probabilities, with no sampled counts.

There is no such uniform gap for unknown broad packets. A sufficiently broad preparation can make the mismatch small. Changing preparations between settings can even fake an exact match. For differences 3 and 1, a uniform packet of length six in the first experiment and a sharp packet in the second give a false zero. The matched version rejects it. Recording which paths the splitters took produces four equally likely final orders even at idle. [Negative tests](test_balance.py)

Two controls use identical integer link alphabets at matched gain. At double gain the parent reads −6, the colours +2, and equal halves read −3 each. At fourfold gain the parent reads −12, the colours +4 and the quarter split gives −3 and −9. Both competitor rules keep the material permutations, calibration of the parent, additive conservation and reciprocal signed shifts. They change the weak shifts. The released binary computes the registered columns. The comparisons use a separate harness that first reproduces all registered path outputs. They are feasible alternative couplings on those registers. The production loader fixes the deployed one.

## What OW-01 can claim

**Partial, expected 🚧.** The material readout resolves the normalized unit and checks the zero without a neutral input. It also excludes a sharp half on all compensated additive comparisons of the seven registered labels. The [electric rule](../../../coupled/electric_run.cpp#L101-L105) sets the very shifts that produce the interference. A continuum of alternative responses $u=td$, $l=(1-t)d$, $c=-d/3$ respects total charge, the same five-letter trace and the same material permutations. Each is a consistent translation on the nonperiodic comparison register. The measured order outcomes reject the alternatives with a split. The common constraints alone do not select the observed outcome.

An [independent selection check](SELECTION.md) gives rank one for conservation on all 153 material terms. A quarter split and the registered assignment agree on all 201 interference comparisons of the ordinary terminal readers. The ring experiment separates them.

The [maintainer's ruling](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) accepts the reading without topology. The [earlier review](https://github.com/openwave-labs/openwave/issues/723) asks where the unit comes from. The missing implication is why this law must couple the links to this response independently of assigning the charge column. A new reading of that same assigned column alone cannot supply it.

## Replay

Release 20261203-electric-seams-v1. The [manifest](../../../runs/manifest.json) SHA-256 is `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The [wiring check](../../row_12/joint_returns/joint_returns.py) uses named gates and reciprocal slots. From RER, set ARCHIVE to the observations directory in the [run guide](../../../RUNS.md#local-data-and-collider). Omit the archive argument for a replay from the deposited comparison files.

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/experiments/return_balance
.venv/bin/python -B "$p/measure.py" --ldc ../large-defect-collider --archive "$ARCHIVE"
.venv/bin/python -B -m pytest -q "$p"
(cd Lean && for f in ../"$p"/*.lean; do lake env lean -j 2 -DwarningAsError=true "$f" || exit 1; done)
~~~
