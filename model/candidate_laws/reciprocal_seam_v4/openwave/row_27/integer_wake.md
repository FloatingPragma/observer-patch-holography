# A material detector after the charges return

**2a · D and L can distinguish the two programmes.** On the eleven-home
guide, exchange the stocks at AB and DL, allow two field writes, then
exchange them back. Compare with a parked copy. All stocks agree after
the return. A fresh isolated DL visit gives exchange-odd probability
**.500000 versus .452933**. A position test after two consecutive
visits without a midway read gives swap probabilities **1 versus .991135**.

[Exact fields and detector rates](integer_wake.json) · [Calculation](integer_wake.py)
· [Independent electric recurrence](test_integer_wake.py) · [Rule](../../SPEC.md)

## Where integer inputs matter

Use the [six-positive preparation](../row_26/free_return.md) on the
Level 202 r3000 registration, release `20261203-electric-seams-v1`,
seed 2026120202, shot 0, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are deterministic simulated follow-ups. Keep labels
0,1,5,1,1,0,1,1,1,5,0 in GABCDEHJKLF order. Count visits at each
contact and field writes from the named handoffs. The schedule is
supplied. During a material visit hold all other contacts and faces.

A sharp integer input e and nonzero exchange jump j can give certain
transfer only at equal prices, \(2e+j=0\). Otherwise the swap amplitude
has modulus bounded strictly below one. At resonance two unobserved visits
suffice. Thus j must be even. The ten registered tree links allow exactly
AB, BC, BK and DL with jumps −4,+4,+4,−4. The nonempty disjoint choices
are these singles and each of the first three paired with DL.

Allow any common incident field that makes a matching and its inverse
sharp. Subtract a copy that parks the same stocks through both rounds.
With one intervening field write the return difference is
\(E_0=-Lj\), where \(L=C^\top A^{-1}C/9\) for face-by-link incidence
C and face areas A. Put \(E_{-1}=0\). After the inverse, the free differences
obey \(E_{n+1}=(2I-L)E_n-E_{n-1}\).
The receipt lists the minimum reduced denominator over every nonzero
electric difference at each stop starting at n = 0. **All exceed one.**
For the original BK and DL pulse the minima are 3, 9, 27 and 486 on
16, 57, 129 and 269 changed links. On any tree admissible on both copies
the starting fluxes and labels therefore coincide. Its placement and sign
probabilities coincide too, since the frozen exterior contributes only a
common phase within each trial.

The [52-face calculation](../row_29/README.md) contains every face
through ring 3 about the BK and DL source. The four possible contacts
touch only rings 0 and 1. One update reaches at most one additional
ring. This proves the comparison through two subsequent writes for all
matchings, through three if only BK and DL are used. No continuation of
the patch beyond its recorded boundary enters.

## The two-write control

Change the launch and matching explicitly. Start with the balanced
tree flux of the six-positive guide, zero magnetic field, and add the
five signed whole-face circulations in `two_writes.loops`. Each triple
gives a dart selecting the face (add 1597170000 to each end) and a signed
number of turns. These preserve divergence. Release immediately on AB,
then DL, two material visits apiece. After two free field writes repeat
the same visits. Keep every trial. A = 1597177764, B = 1597177784,
D = 1597177739 and L = 1597177738.

| Oriented inputs in thirds | AB | DL |
|---|---:|---:|
| Launch | 2 | 2 |
| Before the reverse exchanges | −2 | −2 |
| After both | 2 | 2 |
| Parked, at the same stop | 4/9 | 0 |

All faces incident on those four holders lie within ring 1, so two
free writes use only the recorded patch. The forward replay checks
the exterior sums on every handoff. The parked AB fraction prevents
an AB comparison. Use DL alone on separate stopped copies.

From zero initial magnetic difference the returned electric difference
is \((-3L+L^2)j\). At DL the AB contribution is **2/81**, the DL
contribution **160/81**. Omitting AB leaves the DL input before the
inverse at −164/81, which the field reader can detect but the sharp
material operation cannot accept. The two contributions are an exact
linear decomposition, not separately completed sharp returns.

At DL, \(g=\pi/4\), \(d=-4(e-2)/108\), \(w^2=g^2+d^2\).
The n-visit hop probability is \((g\sin(nw)/w)^2\). One visit gives
odd probability \(1/2-p(1)d/g\) with an exchange-sign analyser.
Errors below .02 per sign probability, or .004 per two-visit hop
probability, resolve the comparison. These are precision requirements.

## Two frequencies and one field interval

On **fresh copies** after the return, D and L can infer the positive
price scale k = 4χ of the [field comparison](../row_26/contact_transfer.md)
without inserting the value of g. On each arm take the hop probabilities
p₁ and p₂ at one and two visits, stopping only once per copy. On the
supplied branch 0 < ω < π/2,

    cos² ω = p₂/(4p₁),     g = ω√p₁/sin ω,
    k = ½√(ω_parked² − ω_active²).

Indeed d is zero in the returned arm and 2k on the parked arm.
The same g on the two arms cancels in the difference and can be checked
separately by the middle formula. Without the branch bound the phase
has aliases. These are half gaps per material visit. The two holders
participated in the earlier transfers and the two true exterior sums
at a given holder differ between arms. The spectral reading supplies
neither a freely transported clock nor a duration for a field write.

The inferred k is 1/27. Allowing absolute error .00001 in each hop
probability gives **.03687 to .03720**, using the monotone endpoints
of the ratios. This uses a common exchange and a common quadratic
scale for the material and field steps. The calibration does not use
the odd detector. It is a calculated precision requirement.

To infer signed work, also read AB and DL immediately after the **first**
free field write on separate active copies. Write Δ for the sum of
the two electric changes from there to just before the inverse.
In the [field balance](../row_26/face_balance.md) a jump j contributes
χj(2E+j−u) with u the electric increment from the last magnetic update.
The first jumps have zero magnetic input. All jumps have 2E+j = 0.
At the inverse j = +4 on both contacts, so the total work into the
field is **W = −kΔ**. This excludes preparation, readout and switching
costs. The test independently checks the mixed term from the final
magnetic reports.

| Extra turns multiplier t | AB at first field write | DL there | Δ | W |
|---:|---:|---:|---:|---:|
| 0 | −37/18 | −19/9 | 1/6 | −1/162 |
| −3 | −34/18 | −19/9 | 0 | 0 |
| −6 | −31/18 | −19/9 | −1/6 | +1/162 |

Add t times the three oriented circulations (7432,7435,+1),
(7768,7780,−2), (7748,7751,−1) to the initial turns. All contacts
still transfer sharply. Both input columns in the first table and
**every fresh DL rate** remain identical. Thus the two spectra alone
cannot identify even the sign of W. With the two pre-inverse fields
fixed by resonance, errors below 1/24 in each first field report
separate the three Δ values. An exact zero needs the structural identity.

**2b · Scope.** Two is the shortest gap for an immediate integer
contrast in this class of synchronous matching and inverse trials.
A zero gap cancels both jumps. The receiver took part in the pulse,
and the trials use distinct local fluxes. This identifies a material
response to the returned electric field. It supplies no independent
clock redshift, light deflection or passive distant material reception.

[A different release](passive_wake.md) leaves both receivers out of the source exchanges.

Replay with
`python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.integer_wake`.
