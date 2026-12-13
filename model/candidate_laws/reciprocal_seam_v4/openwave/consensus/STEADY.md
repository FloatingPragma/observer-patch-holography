# Can the same signal persist while the active contact changes?

**Yes for a specified preparation, even with a moving charge.** The receivers recover the sender's answer at every chosen wait and the mean price stays fixed at every switch. A phase setting distinguishes successive stops. The squared difference of the two price operators cannot remain zero on the charged arm. This trial uses a designed mixture. The [independent sharp launch](REVIEW04.md) is the primary evidence for row 04.

[Construction](steady.py) · [Records](steady.json) · [Private answers](signal.json) · [Direct replay](signal.py) · [Interval bounds](test_meter.py) · [Controls](test_signal.py)

## What is supplied and what follows

Use the [two Level 1 contacts](CUT.md) A = 16–12 then B = 0–16, ordering positions as 0,16,12. Keep the exterior fixed. Follow a marker among identical spectators. For the two colours 2 and 3, either on background 1 or on vacancies, all gates on position and electric readings are identical for the two answers. The charge difference q from the background is 0 or +1 in thirds. Also test one lower on vacancies, q = −3, with compensating colours at 3,4,5. The latter has no private colour answer. The oriented fields in A,B order are (−1,−2) on background 1 and (0,0), (0,−q), (−q,−q) on vacancies.

Let Pᵢ project on the normalized difference of the two endpoint vectors for contact i. The [registered operation](../../SPEC.md#the-local-comparison) on position with its matching link readings is

    Hᵢ = D + 2g Pᵢ,        Uᵢ = exp(−iHᵢ)
    D = 5χ I for equal charge,    D = q²χ diag(0,1,2) on vacancies.

Use g = π/4 and χ = 1/108 from the [bridge comparison](../local_energy/BRANCH.md). Each unitary is symmetric. Supply a small mixture m = I/3 + tZ immediately after A by preparing f = U_B m U_B† at release, with |t| ≤ .1. The three eigenpreparations can be drawn with the eigenvalue weights. Count all draws. To return to m on the next A, it is enough for Z to commute with F = U_A U_B. For equal charges use Z = I − 3S, with S the projection on the uniform unit vector s. Otherwise set

    X + iY = F − tr(F) I/3,       X,Y Hermitian
    Z₀ = tr[(P_A−P_B)Y] X − tr[(P_A−P_B)X] Y
    Z = Z₀ / tr(P_B Z₀).

Both parts commute with the unitary F and are traceless. The denominators for +1 and −3 are approximately −.004209 and −.037766. The [interval check](test_meter.py) bounds them away from zero and each absolute row sum of Z below 2.6. Thus both signs of the perturbation are physical mixtures. In all three cases tr(P_A Z) = tr(P_B Z) = 1.

Conjugating F by U_B gives Fᵀ. The same substitution sends X,Y to their transposes, so f = mᵀ. For equal charges S is fixed by each contact. It follows that **every real symmetric observable** has the same mean at both stops. At every count the two odd probabilities are p = 1/3 + t and both generator means are tr(Dm) + 2g p. This design chose the mean equality. The consequences for local scans, the electric term and other terminal settings then follow from the gates.

On separate terminal copies record B odd, B even with the marker on the pair, or B even with the marker outside. At zero all three probabilities are 1/3. There is one completion of odd and two of even. Thus the binary entropy derivative is ln 2 while the mean log completion derivative is −ln 2. The two [local estimates](CUT.md) agree on p. The exchange derivative is 2g in all three cases.

| Difference in charge | Derivative of full mean price | Binary entropy derivative divided by that derivative |
|---|---:|---:|
| 0 | 1.57079633 | .44127120 |
| +1 | 1.57152901 | .44106547 |
| −3 | 1.62988198 | .42527446 |

The measured electric term changes the conversion. This rules out using the same multiplier on the **total** phase slope to infer this register's entropy slope on all three inputs.

## What changes while the means agree?

At t = .1 on vacancies the sender can use colour 2, colour 3 or their normalized sum or difference. The receivers learn the basis after the wait and test the delivered answer wherever it arrives. Since the operations factor as identity on that choice, success is one at every stopping count. The [eight direct stops](signal.json) extend to count 257. B odd has probability .433333. Marking location just before analysis gives .331362. A terminal quarter turn on the marker at 0 before reading B gives .332762 at even counts and .329963 at odd counts. A frozen copy loses this alternating difference. These terminal sign analyses include the electric write. The local reconstruction in [CUT](CUT.md) is specifically at B after A. Measuring position before and after an active visit on other copies detects a move with probability above .33. That intervention changes subsequent probabilities.

The mean alone also hides a distinction. With C the end-to-end transposition, obtained by conjugating one whole swap by the other, direct multiplication gives

    (H_A−H_B)² = 3g²(I−S) = 2g²(P_A+P_B+P_C).

This is inferred from three signs on separate copies. It is a squared operator difference, distinct from a distribution of work along a measured trajectory. For any input, sum this comparison over two successive stops separated by Uᵢ. The largest eigenvalue of S + Uᵢ† S Uᵢ is 1 + |⟨s,Uᵢs⟩|, by restricting to the span of the two unit vectors. The sum is therefore at least

    3g² (1 − |⟨s,Uᵢs⟩|).

For **either** visit on **either** charged trial the interval check gives a lower bound above .0000503. The equal-charge uniform mode has zero. No all-input balance or zero work per trial follows from this family. [Replay](README.md#replay) uses the Level 1 manifest given in [CUT](CUT.md).
