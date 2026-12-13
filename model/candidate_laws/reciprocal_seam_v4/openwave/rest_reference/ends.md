# Can a price local to the crossing restore exact balance at a weak step?

**No, if observers keep the same kinetic calibration at the two ends.** Even comparing only zero and the smallest positive circulation rules out a conserved real mean of this form for every launch. The proof needs no bound on the size, range within each wing, or dependence on voltage of the price near the crossing. It concerns exact conservation. [Measured approximate balance](step.md) can be excellent.

[Operational four-holder bound](weak.md) · [Order and counterexample tests](test_ends.py) · [Native guide and calibration](step.json) · [Single strong setting](clean.md) · [Charged action](../transfer/calendar.md)

## The comparison

Use the [same 200 holders, writes and clocks](step.md#which-reports-are-compared) and any two integer settings 0 and u ≠ 0. At each setting remove the common price of the exterior and the left plateau. During five counts the right plateau adds h = 10u/27. Keep a single phase convention identifying each location with its own writes after adding the same exterior circulation. Observers at **4174** and **175** are at the two ends.

Suppose a proposed price Kᵤ is a real mean on mixtures, represented by a Hermitian comparison. Test its mean before and after one sweep on separate copies. Equality for every sharp location and every equal pair with relative phase 1 or i is sufficient by polarization. The inputs and any joint questions must retain the corresponding writes coherently. This is a theorem about the comparisons a proposed detector would give. The [sixteen simulations](step.json) sample specific launches and do not certify equality on this whole family.

Admit any Kᵤ satisfying the following two requirements.

* The price column at each end belongs to its own wing. In particular there may be arbitrary couplings from the left end to any other left location, with the analogous freedom on the right.
* After dropping one common scalar, the left column is unchanged from zero bias and the right column changes by h times the right endpoint vector. This assumption can be tested by the same sharp and pair questions with one member at that end. For example, it holds for any fixed Hermitian kinetic price on each isolated wing plus the electric price, even with an arbitrary setting-dependent correction on **all 198 interior locations**.

The result applies to any prescribed nonzero relative change of end prices in place of h. It excludes allowance for those corrections under the stated endpoint conditions. The [one-setting argument](clean.md) treats a different class, allowing connections from the guard to the endpoints.

## Two bases made of histories

Let Uᵤ advance one complete sweep, let e and r denote the first and last position, and use powers with either sign as a mathematical basis. Negative powers need no reversed physical clock.

Every link has a nonzero transfer. At the bridge this follows from g sin(ω)/ω with g = π/4 and ω² = g² + (u/27)². An integer u cannot give ω a positive integer multiple of π since π² is irrational. An eigenvector vanishing at e would vanish there before and after its sole contact. The neighbour must then vanish on both sides of that visit too. In the rest of the period that neighbour has just one other contact and diagonal phases. Propagate the argument to the far end. This proves that no eigenvector vanishes at e. Degeneracy would give a vanishing linear combination, so the spectrum is simple. In that eigenbasis any N consecutive powers applied to e form a basis by the Vandermonde determinant. The same holds at r.

From each end read the list of visit times up to and **including** the bridge. Let A count consecutive rises and D consecutive falls in that list. Adjacent links never tie. The first possible bridge visit from that end occurs in forward sweep D+1. A fall requires waiting for another sweep. In reverse order the first possible visit is in backward sweep A+1. In particular none of the vectors

    Uᵤʲ e,     −A ≤ j ≤ D

has reached the bridge visit, though it may occupy the site beside it. They agree exactly with those at zero bias. There are A+D+1 vectors, the number of left positions. By independence they span the left wing. Starting at r instead, each vector on its corresponding interval equals exp(−ijh) U₀ʲ r. These vectors span the right wing. No trajectory through the bridge has been approximated.

| End | A | D | Powers |
|---|---:|---:|---|
| 4174 | 49 | 50 | −49 through 50 |
| 175 | 51 | 48 | −51 through 48 |

## Incompatibility

Conservation for all launches gives KᵤUᵤ = UᵤKᵤ. Expand Kᵤ e in the left basis. Because the vector and basis are unchanged, it has the same coefficients cⱼ as at zero bias. By commutation this expansion propagates to every power applied to e, hence

    Kᵤ = Σ cⱼ Uᵤʲ,        K₀ = Σ cⱼ U₀ʲ.

Expanding from r also gives operator identities. At each setting both expansions must agree coefficient by coefficient after padding with zeros. Indeed both intervals include 0 and together occupy at most N−1 consecutive powers, which are independent even on e. In particular no term outside the right interval is needed.

Subtract the two price columns at r in the zero-bias right basis. The proposed equality becomes

    Σ cⱼ (exp(−ijh) − 1) U₀ʲ r = h r.

The coefficient of j = 0 on the left is zero. The coefficient on the right is h. This contradiction holds for **any open single-marker path**, any cut, any fixed repeated order with one nonzero transfer per bond and arbitrary diagonal waits, provided every history avoiding the bridge visit acquires the same additional phase per sweep within its wing. In this experiment the price shift is scalar in each wing at every count, including waits. The two wings may differ in length.

## What the proof leaves open

Cutting the bridge makes the two bases stop at the cut. Then h times the right indicator is conserved. Letting the order change, including an independent work reservoir, or allowing the kinetic detector itself to change its end comparisons can evade the assumptions. Indeed the generator of a whole sweep has [long-range entries](reach.md). It is a conserved phase comparison. The argument does not preclude a nonlocal or approximate effective energy, and supplies no absolute price for an individual stock. It explains why changing just the contact price cannot give a universal exact rest-energy calibration on this preparation.
