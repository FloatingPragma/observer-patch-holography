# Can matter distinguish which way the field work went?

**Yes, with an exchange-sign measurement.** The two pulses below
leave the same energy in the difference field, 1/18 in model units.
One removes 1/36 from the incident field in total and the other adds
1/36. After the charges return, the two material detectors give
identical hop rates in the two trials at every integer count. Their
odd-sign rates distinguish the direction of the work in one count.

[Record](paired_work.json) · [Forward calculation](paired_work.py) ·
[Independent field calculation](test_paired_pullback.py) ·
[Resolution and controls](test_paired_work.py) · [Lean identities](DetuningWork.lean)

## 2a · Two separate clocks and one recorded input

Use the [eleven-home registration](settled_bc.md) from Level 202,
release `20261203-electric-seams-v1`, seed 2026120202, shot zero.
The [record](paired_work.json) pins both manifest SHA-256 digests.
The two cuts share a draw. This is a simulated follow-up with a
**rearranged** preparation. The [BC control](../row_23/integer_probe.md)
uses the original guide charges.

Keep G,F vacant. Put lower singles at B,L, neutral uppers at K,D and
positive singles on A,C,E,H,J. Supply a balancing positive at X
(1597177765). Start with zero magnetic entries. Before adding the
signed face circulations in the record, set the fluxes on
GA AB BC CD DE EH AJ BK DL EF GX to (1,3,0,1,−2,−1,−1,0,3,0,−1).
Each circulation adds the stated integer around the oriented boundary
selected by its first dart. These preserve all charges. They change
the incoming fields while keeping the two measured starting readings fixed.

1. Count one free field write. Book whole exchanges B→K
   (1597177784→1597177787) and D→L (1597177739→1597177738).
   The jumps in thirds are (+3,−3). Make one more free write and undo
   both exchanges. Run matched blanks without bookings.
2. On fresh copies stop at launch, after both blank writes or after
   the return. Hold the faces and all other contacts. At each stop,
   separately release BK or DL under the [unchanged local rule](../../SPEC.md).
   Retain the actual exterior for that copy. Given E on the contact,
   the remaining outward sums are q(left)−E and q(right)+E. They can
   differ across stops. Both endpoints agree on the electric difference.
3. The holders start their material count at that release. After one
   visit read the probability p of a swap by locating the lower.
   On separate copies read the odd probability o of the full exchange,
   including its electric write. This requires a coherent sign analyser.
   Reserve a two-visit hop with no intermediate observation.

This schedule hands a sharp reading from one operation to another.
It supplies the stops and bookings. Material and transverse field
evolution never run simultaneously. Each field update preserves the
divergence at every endpoint. The handoff uses only integer contact
fluxes, with no rounding of fractional field data.

## What the observers can infer

| Preparation | Launch BK, DL | Blank | Return | Hop at either returned contact | Odd at either returned contact | W | ℰ |
|---|---|---|---|---:|---:|---:|---:|
| I | 0,3 | 0,0 | −1,1 | .49996645 | .49115865 | −1/36 | 1/18 |
| II | 0,3 | −1,1 | −2,2 | .49996645 | .50884135 | +1/36 | 1/18 |

W is the change of the [field invariant](rail_work.md) across both
bookings. Positive W means the field gains energy. ℰ is the conserved
energy of the [difference from the blank](return_work.md). The
direct field calculation evaluates both booking costs separately.
The material decoder receives only the rates. The measured BC
[exchange calibration](../row_23/blind_gap.md) supplies g for the
absolute comparison in model units.

At contact i the half-difference of the two electric prices is
dᵢ(E) = χ jᵢ(E+jᵢ/2), with χ = 1/108 on the registered rule. On the
two possible orders the generator after removing a common phase has
diagonal −dᵢ,dᵢ and off-diagonal −g. Thus for w² = g²+dᵢ²,

    p(n) = (g sin(nw)/w)²,    o = 1/2 − p(1)dᵢ/g.
    rᵢ = (1/2 − o)/p(1),     S = r_BK + r_DL.

At each returned contact d is +1/72 in I and −1/72 in II. The
corresponding blank values are +1/24 in I and +1/72 in II. Every hop rate is
even in d. The sign reading retains the missing information. The
reserved hop rate is 1−(2p−1)²−(1−2o)², here .99968732 at either return.

Subtracting the detunings cancels each term in j². The [finite
identities](DetuningWork.lean), together with [the work
formula](ReturnWork.lean), give in a common energy convention

    g(S_launch − S_return) = χ j·(E_launch − E_return) = W
    g(S_blank  − S_return) = χ j·(E_blank  − E_return) = ℰ.

Consequently the ratio of the first measured difference to the second
is **−1/2 or +1/2**. It needs no value of the common positive g, no
frequency branch and no absolute electric offset. For errors of .0001
per probability, p > .49 and |r| < .054 give error below
e = 1.054(.0001)/(.49−.0001) per r. Each difference costs at most 4e.
The true denominator exceeds .0707, giving a ratio error below
6e/(.0707−4e) < .019. This is a resolution requirement on the stated
preparations. Reversing the signs at return reverses the work
inference and preserves all hop rates.

### Each contact can use its own clock

Even the common rate assumption can be removed for the ratio. Divide
the local differences **before** combining them. At each link use

    Rᵢ = (rᵢ,launch − rᵢ,return)/(rᵢ,blank − rᵢ,return).

The two field contributions to ℰ are equal since
jᵢ(Eᵢ,blank−Eᵢ,return) = 3 at both links. Thus W/ℰ is the average
of the two Rᵢ. They are (1,−2) in I and (2,−1) in II. Each local
scale cancels if stable across its three stops. No synchronization or
conversion between local clock units enters this ratio. On these rate
panels the denominators exceed .03535. The error in each R is at most
(1 + |R| + |R−1|)e/(.03535−2e) because the same returned reading
appears in both differences. The average error bound in each preparation
is 4e/(.03535−2e) < .025. Check the margins again on other clocks.

For a control divide all DL slopes by three before combining them.
Pooling the raw slopes incorrectly gives +1/4 in I. Local division
still gives −1/2. This control changes the comparison of the displays
and leaves the registered law unchanged.

## Why two exchanges?

[Exhaust all disjoint choices](test_integer_pairs.py) on the ten
guide contacts with freely assigned vacancy or single labels. Each
firing link has jump ±1, ±3 or ±4. The integer input of the
[material routine](../../dynamics.py) requires an integer change
between a blank and a return if both are to be read this way.
For a single link the ratio of return to jump in magnitude is 1/6
or 2/9, so no nonzero jump works.

Of 24,540 distinct nonzero jump assignments, exactly six give integer
changes at every firing link. GA and BK must both jump by +3 or both
by −3. EH and DL, or BK and DL, must jump by opposite threes.
The change on each is −jᵢ/3. This is minimal within this ten-link,
one-write, disjoint protocol. It does not require integral readings
at spectator links. The two preparations above additionally make
the individual blank readings integral. The base tree with the
circulations removed gives (−53/162,1/2) there and fails this test.

## 2b · What remains for mass and gravity?

The ratio compares two readings of the same field response in an
unchanged law. A rescaling of the entire field action can preserve
both local field updates and all the isolated material rates. The
absolute comparison uses the model's choice of common normalization.
A [controller measurement](../row_23/pulse_gap.md#which-extra-comparison-would-fix-the-unit)
would have to account independently for energy delivered through
the switches. The sign detector measures the response of released
matter to the retained field. It gives no receipt for energy deposited
in that matter, no rest mass and no clock or curvature response.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.paired_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_paired_work" "$m.test_paired_pullback" "$m.test_integer_pairs"
~~~

From `Lean/` run
`lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/DetuningWork.lean`.
