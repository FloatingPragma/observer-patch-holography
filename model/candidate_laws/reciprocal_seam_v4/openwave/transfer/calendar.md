# A charged path reduces to two contact layers

**At the end of each full sweep, any fixed ordering of the contacts on an open path gives the same two alternating layers after an explicit change of preparation and detector.** The number L of matched counts per sweep still matters. All electric interactions remain. On the [signed ten](../row_13/escape.md) this gives the same return and fragment comparisons at counts 4, 12 and 20, including their complex phases.

[Calculation](calendar.py) · [Receiver probabilities](calendar.json) · [All orders through six holders](test_calendar.py) · [Neutral prefix argument](../calibration/INVARIANT.md#from-the-recorded-priorities-to-alternating-contacts) · [Registered law](../../SPEC.md#the-local-comparison)

## A test at six holders

Use the six holders in the receipt, from 1557804352 to 1557806862. Orient the five links down this list, starting at link 0. Supply the labels 5, 1, 1, 1, 4, 0 in order, with no exterior flux. These are one lower, three colours of the same name, one upper and a vacancy. Compare the normalized sum of this word and its full exchange on link 0. Each alternative includes its own electric writes. The first link reads −3 or +1 in thirds. The relative phase is supplied. A measurement of that link during preparation would distinguish the alternatives.

Count continuing records from release, including waits. The matchings in each sweep are (2), (3,1), (0,4). On fresh copies ask whether 1557804352 reports the lower at the selected stop. This requires no phase reference at detection. The [receipt](calendar.json) gives all six receivers. The controls deliberately omit one part of the calculation while keeping the same terminal question.

| Calculation | Count 3 | Count 9 |
|---|---:|---:|
| Registered release | .571792 | .097366 |
| Two layers with the full transformation | .571792 | .097366 |
| Drop the initial and final phase correction P | .608115 | .100226 |
| Drop the contact prefix Q | .402970 | .198245 |
| Shorten L from three to two inside the reduced sweep only | .577198 | .104464 |

An absolute error of .002 per probability would distinguish all three omissions from the native answer at count 3. This budget includes launch and detector errors. On a sharp input and sharp terminal word, dropping P on both ends would be invisible. The coherent launch makes this a discriminating test.

## Place each contact on its own electric interval

Fix one path, a common boundary account and any inventory admitted by v4. Hold spectators fixed. Each link acts once per repeated sweep. Other than the specified contacts and their electric costs, no operation distinguishes the words in flight. Let F_i be the signed electric reading on link i in thirds, S_i the full exchange with its write, X_i = I − S_i and

    D_i = F_i²/108,     D = Σ_i D_i,     E(s) = exp(−isD),     g = π/4.

Each D_i denotes a diagonal operator, potentially depending on all charges on one side of its cut. For i ≠ j, exchanging on j leaves F_i unchanged. Hence [D_i,S_j] = 0. Disjoint exchanges commute. The following calculation does **not** require [D_i,S_i] = 0.

Let t_i be the matched count index of the active interval, starting at zero. Put a_i = t_i+1/2 and define

    T_i = exp(iD_i/2) exp[−i(D_i + gX_i)] exp(iD_i/2),
    B_i(a) = exp[−i(L−a)D_i] T_i exp(−iaD_i).

At a = a_i this is t_i idle electric intervals on the right, one joint interval and L−1−t_i idle intervals on the left. The registered sweep U therefore equals the product of the B_i(a_i) in visit order, earliest on the right. Move each idle factor to its own visit, crossing only other links' operations. This is an exact factorization of the registered exponential on each matching.

The code evaluates T_i on each exchanged pair directly. At an output word w let d = [D_i(S_i w)−D_i(w)]/2 and ω² = g²+d². Then

    (T_i ψ)(w) = exp(−ig) [
        exp(−id)(cos ω + i d sin(ω)/ω) ψ(w)
        + i g sin(ω)/ω (S_i ψ)(w) ].

This follows by subtracting the two-word mean and squaring the traceless part. At equal prices the expression acts on either swap sign. It also covers the real five-dimensional colour representation of the signed ten.

## Match the clocks, then reorder the visits

Set b_i = L/4 on even links and 3L/4 on odd links. The diagonal correction

    P = exp[i Σ_i (b_i−a_i)D_i]

gives P B_i(a_i) P† = B_i(b_i) simultaneously for all i. This follows from the cross-link commutators. The contact order of P U P† is still the original one.

Use the [height construction](../calibration/INVARIANT.md#from-the-recorded-priorities-to-alternating-contacts) on these new link operators. Set h₀ = 0 and h_{i+1} = h_i + sign(a_{i+1}−a_i). Adjacent links cannot share a count. Give visit m ≥ 0 of link i the label 2m+h_i. Let H be the least **even** integer at least max h. The prefix Q applies all visits below H in increasing label order, each using B_i(b_i). Each label contains disjoint links. Starting at H the labels give complete even and odd layers.

Let V apply the even layer and then the odd one. Both Q(P U P†) and VQ apply exactly the visits below H+2. For each adjacent pair of links their relative order agrees because their labels differ by one and the earlier visit has the lower label. Swapping disjoint operations suffices to equate the products. Thus

    W = QP,      W U = V W,      Uᵐ = W† Vᵐ W.

Collect the commuting electric factors once more. With T_even and T_odd the products of the indicated turns,

    V = E(L/4) T_odd E(L/2) T_even E(L/4).

For L ≥ 2 define U_M = exp[−i(D+g Σ_{i∈M} X_i)] and δ = (L−2)/4. Equivalently,

    V = E(δ) U_odd E(2δ) U_even E(δ).

Here the full field runs during both active intervals. The two extra outside intervals and the middle one supply the remaining L−2. For a single link with L = 1 the first formula reduces to its native visit. No exchange-only approximation has been used.

## The action and the detector

In the [source action](../../research/observer_clock/ACTION.md#1-the-coherent-action-from-the-material-service) use the four electric quarter intervals combined as above and the two joint intervals. In phase units the integrand is

    (i/2)(ψ†ψ̇ − ψ̇†ψ) − Σ_i ‖F_i ψ‖²/108 − (π/8) Σ_{i∈M} ‖(I−S_i)ψ‖².

Take M empty on electric-only intervals. Varying ψ† gives the corresponding exponentials because X_i² = 2X_i. This representation predicts the matched sweep records with the transformed boundary data. Its fractional intervals are an interpolation of the calculation. Observers still count the original L records. For a native stop inside a sweep append the actual unmatched visits after W†. A two-count schedule cannot be substituted for L counts.

For a launch x and detector effect J the reduced calculation uses Wx and W J W†. It computes exactly the probability of J on Uᵐx. The native experiment need not install either transformation. To realize the reduced apparatus physically one would have to supply both W and its inverse, including signs of electric phases, control of the joint turns and erasure of any branch records. The following counts are per transformation, before combining diagonal operations. Each B_i(b_i) takes a local joint turn with idle phases b_i−1/2 before and L−b_i−1/2 after. P adds one phase on each changed link.

| Path | P phases | Joint turns in Q | Disjoint layers in Q | Flanking link phases |
|---|---:|---:|---:|---:|
| Six holders | 5 | 3 | 2 | 6 |
| Twelve holders | 11 | 13 | 4 | 26 |

The inverse costs the reverse sequence with adjoints. These operations and the preparation and terminal comparison require separate apparatus time and work if performed. The registered schedule does not provide arbitrary such controls for free.

## Why the middle gap appears one sweep early

On the twelve-holder route let G ask only whether positions 5 and 6 are vacant. Write B_i for B_i(b_i). The actual prefix has a special property,

    Q = R (P U P†),    R = B₉ B₇ B₈ B₂†,    W = R P U.

In chronological order the original visits are (8,4,0), (9,3,7,1), (6,10,2), (5). Move 2 past 5 and cancel it, then append 8,7,9. This differs from the prefix (8), (7,9), (0,4,6,8,10), (1,3,5,7,9) only by disjoint reorderings. Neither R nor the diagonal P changes the two middle occupations. Hence

    W† G W = U† G U.

For **any** input the bare G in the transformed frame therefore gives the native gap probability one full sweep later. For a same-count reading the transformed detector remains W G W†.

For example, apply the [coherent fragment flag](../row_13/herald.md) J at count 20. Keep the binary success outcome without recording internal alternatives. In the reduced frame apply W J W† and normalize the successful output. Across all six-column launches, asking the bare G immediately then gives .25000477–.25006427, the **count-24** conditional range. After one further reduced sweep the same bare G gives .03098215–.05899760, the **count-28** range. The two stops are separate experiments without an intervening gap measurement. Immediately after the flag the native gap is certain.

This clock shift uses the particular R and detector. It gives no permission to leave the flag itself untransformed. On the uninterrupted release, applying bare J in the reduced frame at count 20 would give 6.72–131.90 successes per million, versus 37.34–610.70 with the correct detector. For sequential measurements transform every outcome operator, including its action on the surviving amplitudes, at the relevant boundary.

## Checks and scope

On the twelve-holder guide the calculation uses all 83,160 words and five colour directions per word. Apply W to all six signed launches. At one, three and five reduced sweeps undo W and compare the complete 6 × 6 return and 16 × 6 two-fragment amplitude blocks to the [native receipt](../row_13/escape.json). Every complex entry agrees within 2 × 10⁻¹³ numerically. For N with the minority in the first triple the projected fragment probability is zero at count 4, .00000226443 at 12 and .000260584 at 20. The tiny residual at 4 is roundoff. Resolving these complex blocks as measurements would require the [coherent reference](../row_13/memory.md#compare-amplitudes-at-the-holders). The binary fragment test alone needs no such arm.

Independent dense exponentials test all input columns for 153 priorities through six holders with one lower among colours, including reversed link orientations and fixed boundary offsets. A further five-holder test has three distinct colours, one upper and one lower. Two orders with L = 3 give the same reduced matrix even though native word probabilities differ. Changing L to 2 changes the magnitude of the sweep trace from 27.550486 to 28.882809. Even its spectrum can depend on the duration.

This identity reduces a repeated open path with aligned clocks. It supplies no universal clock, no spatially local detector of bounded depth as the path grows, and no conserved physical energy. The first interval generator can still change at a switch. In particular the neutral [sign conservation proof](../calibration/INVARIANT.md) cannot be transferred by dropping the electric terms on charged inputs. Independent work and stress comparisons remain necessary.

Both routes use release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Wiring and priorities come from the release. Launches, control and terminal comparisons are simulated follow-ups. Add `--mounted` to the first Python command to check the mounted release.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.transfer
.venv/bin/python -B -W error -m "$p.calendar"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_calendar"
~~~
