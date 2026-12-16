# Two neighbours weigh the same source across one write

**Holders 2 and 3 can each infer the change in conserved exchange from their own two signs.** The first comparison is shared. Both observers can use the very same trials, including the disturbance of that comparison. A control shows why measuring the entropy of all three signs together gives a different answer.

[Exact effects](live_overlap.py) · [Joint probabilities](live_overlap.json) · [Independent replay](test_live_overlap.py) · [Lean](LiveOverlap.lean) · [All deterministic reports](live_partitions.md)

## 2a · What goes in the two journals?

Use the [six neutral holders](offset_inputs.json) of Level 202 r13952, entry 1235, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Holders 2 and 3 are 1370901768 and 1370899716. Start before B. These simulated follow-ups use the registered turns, supplied repeat preparations and sharp exchange-sign analysers preserving coherence within each answer.

* Compare two [steady three-upper preparations](crossing_bit.md) with matching joint exterior 1256 at both unprobed appointments. The exterior need only agree within the pair.
* At count 0 both observers record the sign on 23. Leave 45 unmeasured. Let B act. At the next continuing write, before A, holder 2 receives the sign on 12 and holder 3 the sign on 34. Keep all trials. One copy gives both two-sign records. On fresh copies reflect the apparatus, starting with 45 and leaving 23 unmeasured. Holders 5 and 4 then read 56 and 34 respectively.
* Let b be the change of the first odd frequency. Let x and y be the changes of the two **joint** frequencies of even then odd at holders 2 and 3 respectively. Measure the conserved [exchange derivative](../row_23/fold_action.md) separately on unprobed copies.

The two predictions of that unprobed change are

    ΔQ₂ = (52b − 4x)/10,           ΔQ₃ = (37b + 4y)/7.

On the [full-support F pair](exterior_pair.md) the first rate is unchanged. The later joint frequencies change by −.03136609 and +.02195626. Both predict **ΔQ = .01254643**. On −V₀ all three changes vanish while the 000 rate, in order 23,12,34 with odd coded 1, increases from .354323 to .369959. Absolute errors ε on each of b,x,y cost at most 5.6ε and 41ε/7 on the estimates. At ε=.001 either separates F from the control. Use twice the individual rate error for a difference.

**Why the preparation matters.** Launching 004044 or 040404 instead gives precisely the same eight probabilities and a difference of two units in Q. Use the [six-write reconstruction](../row_23/local_total.md) on arbitrary moving inputs.

## 1 · Which unresolved alternatives can they measure?

At the second appointment let P project onto the first odd sign and T onto the next. P commutes with B. The order of the two comparisons still matters because P and T do not commute. On binary letters 4PTP=P and 4TPT=T. The projector W onto the joint span of their ranges satisfies

    3W = 3P + 4(I−P)T(I−P) = 4(P+T−PT−TP).

[Lean](LiveOverlap.lean) checks the operator identity and idempotence after scaling. The coefficient 4/3 corrects for the chance of seeing the second odd answer on the part of W orthogonal to P. Thus the two changes in W frequency are U=b+4x/3 and V=b+4y/3. They estimate probabilities on a repeat preparation. A particular even-odd trial need not have measured W sharply.

On the [four matched directions](../row_23/neutral_balance.md), with c the unprobed 34 odd change, the exact effects give

    3U = −20c+15b,        3V = 14c−6b,        ΔQ = 2c+4b.

Eliminating c gives both local estimators and the pooled identity **15ΔQ = 34U + 55V**. The same coefficients work at the reflected end. One contribution alone need not have the sign of the total.

## 2a · A finite entropy balance, with its register specified

The reconstructed frequencies of (I−W,P,W−P) are (1−w,p,w−p). Their ranks on the twenty words are 8,6,6. Using the measured mean log rank Z as a proposed edge term gives

    Z = (1−w) ln 8 + w ln 6,
    H(1−w,p,w−p) + Z ≤ ln 20.

The gap is the relative entropy of the three frequencies to (8,6,6)/20. At that uniform reference the entropy slope is ln(4/3) w′ and the edge slope is its negative. [Lean](LiveOverlap.lean) verifies the derivatives. This is a saturated ceiling on one specified comparison and is consistent with the [bulk and edge convention](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L40-L88). The two triples overlap. Their unresolved ranks include the rest of the preparation. Identifying these ranks with an independently measured area requires more evidence.

### Can actual two-sign records measure the same source?

Yes, with a stated choice of exposure. At either holder the four **recorded** frequencies at the uniform reference are (19,9,9,3)/40. The odd-odd branch has probability p/4. Put A=ln(19/3)/4 and B₀=3 ln(19/9)/4. The two Shannon derivatives are

    K₂ = A b + B₀ U,         K₃ = A b + B₀ V.

If one holder is chosen independently per trial and its identity recorded, there is exactly one exposure making the joint entropy insensitive to redistributions at fixed Q. Setting the coefficient of the variation (c,b)=(−2,1) to zero gives

    Pr(2) = (34B₀−3A)/(89B₀) = .35426655,
    K = [(17A+15B₀)/89] ΔQ = .18259467 ΔQ.

This is an instrument calibration derived from the fixed-total comparison. The two mean scores against the reference obey the same linear identities at finite changes. Actual entropy differences also subtract relative entropy. [The binary alternative](live_bit.md) interrogates an additional contact. Its omitted answer still affects the dynamics.

## 2b · Does this establish a gravitational region?

The comparison gives an entropy slope proportional to the conserved total, with a supplied sampling convention. A displaced aperture must also distinguish *where* that total is. The [single-record test](live_partitions.md) shows why assigning one of the unweighted registers to an enclosing ball fails at the proposed lengths. Matching physical volumes, independent boundary variations, the proper-time conversion and the strength of the response are open. No direct observation of a tiny pull is needed once those hypotheses and the remaining geometric implications hold.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.live_overlap` from RER. From `Lean` run `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/LiveOverlap.lean`.
