# Can both three-member boundaries remain closed?

**On either full release, in any 37 consecutive stops, a prescribed
random stop has probability at least 4/770869 of a true vacancy after
occupied rank 3 or 6.** Even the sixth boundary alone has a positive
73-stop floor. This excludes perfect closure at all phases even on a
sweep eigenbranch. A bound cluster with short tails could pass.

[Exact weights](breakup_window.json) · [Calculation](breakup_window.py) ·
[Checks](test_breakup_window.py) · [Sign test at count nine](tagged_open.md)

## 2a · What the holders compare

Use the [registered route](front_gap.json) of [the two low lines](neutral_window.md)
on Level 202 r7904, release `20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Park 1557807087 with an upper on N or lower on P. Between 1557807085
and 1557806862 place six positives, m uppers and 3−m lowers on the
456 mobile sites, m=1 on N or 2 on P. Keep the incoming cut 0 or −3
in thirds, zero exterior, parked faces and every electric write.
The bound covers arbitrary coherent arrangements and mixtures in
each inventory. The appointments and release are supplied follow-ups.

Use fresh copies. Starting at any chosen age, including before A,
pick one stop by the receipt's relative weights in order. Count each
holder's continuing records including waits on the repeated A…G
schedule. Only at that stop compare occupancy, counting a neutral
upper as occupied. Divide the occupied sites in order into threes.
Score one if either boundary contains at least one vacancy. Keep
all attempts. With ideal calibration 600,000 independent trials miss
every opening with probability below .045. Charge alone can confuse
[uppers with vacancies](neutral_gap.md).

Both sides contain charged members. After six, with u uppers on the
left, the cut is −3(m−1)+6−u modulo four, always nonzero.
After three it can vanish on P. For the sixth gap alone use the
73-stop weights, giving at least **64/580636522803**. This tiny
guarantee addresses a specific [exposed cut](charged_floor.md).
Neither a neutral upper nor a single runaway member leaving eight
packed can trigger these tests.

## 1 · Opening one rank farther despite interference

Let gⱼ(t) be the probability that gap j is nonempty, including
g₀ before the first member and g₉ after the last. For each internal j,

    gⱼ₋₁(t), gⱼ₊₁(t) ≤ (K gⱼ)(t) = (7/2) Σ_{s=t−6}^{t+6} gⱼ(s).

To see the first bound, fix rank j at x with x−1 vacant. Call the
probability L(x). Let R(y) require that rank at y with y+1 vacant.
The two sums over sites are gⱼ₋₁ and gⱼ. At contact x−1,x the
alternatives L(x) and R(x−1) exhaust a block of conserved mass w.
The prefix count and one occupant on this bond fix the block.
Simultaneous disjoint contacts preserve it.

By the [two-orientation comparison](moving_ten.md) each stay block
has norm ≤5/7. Indeed the squared hop is at least 24/49 for the
allowed electric cuts of magnitude ≤6. Hence the sum of the two L
probabilities on either side is ≤(1+5/7)w by the two-projector norm
bound. The two R probabilities sum to ≥2w/7. Thus L on the nearer
side is ≤(5/2)R on that side plus (7/2)R on the farther side.

From t go forward or backward to this contact, choosing the direction
that avoids x−2,x−1 before reaching it. Both stops lie within six
counts since neighbouring phases differ. At the outside boundary use
the same rule with a fictitious distinct phase. Until the contact
only x,x+1 can change L, at most once. If both sites are occupied
their contribution persists. Otherwise the possible loss is bounded
by R(x) just before crossing that intervening contact in the chosen
direction. This reasoning adds probabilities of orthogonal sectors,
without imposing a measured history.

On summing over x, each R(y) can occur as a primary term from x=y+1
and once as an intervening term from x=y. In the latter case the
primary rule for y+1 heads the same way, since it avoids the contact
just beyond the intervening one. Thus the extra unit only joins a
near weight 5/2. The receipt checks this envelope at every phase
and in reflection, giving the other inequality too.

Every layout has at least one nonempty gap. Bound the ten probabilities
at the central stop by transferring each to the nearer of 3 and 6.
Then 1 ≤ (I+2K+K²+K³)(g₃+g₆). The union costs at most a factor two.
For rank 6 alone use I+2K+2K²+2K³+K⁴+K⁵+K⁶. Normalizing the coefficients
gives the stated probabilities. Averaging the window origins over
seven phases gives the same bounds for phase means on a stationary
sweep branch.

## 2a · A calibration with a larger signal

Pack the last nine sites 447…455 before A with the same inventory.
This separate input has no internal vacancy. The rightmost vacancy
can first reach 449 (1557804864) via 446→447 at D4, 447→448 at B9
and 448→449 at A15. Only these three transfers together can give
that result at A15. At each crossing the destination is occupied
and the only possible arrival has the requisite incident vacancy.
Inserting the transfer blocks in the amplitude therefore leaves
the result unchanged. Each maps distinct words to distinct outputs
with squared singular values in [24/49,1/2]. All intervening
operations up to the next crossing preserve the advancing front.

At A15 the third gap is open exactly when 449 is vacant. Its probability
is between (24/49)³ and 1/8. Withhold only that last exchange, keeping
the electric wait, and it is zero. No claim follows about the survival
of individual tags, simultaneous separation of all three groups,
long-distance escape, breakup energy or a rest-mass ordering.
