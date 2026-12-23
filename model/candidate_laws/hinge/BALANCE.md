# The entropy reading that packet energy misses

[Hinge](README.md) · [Scorecard](SCORECARD.md) · [Experiment](balance.py) · [Tests](test_balance.py) · [Separate fixed-total experiment](ENTROPY_SECTOR.md)

**Cell 0 can measure a three-cell entropy contribution from two of its own triplets.** Two preparations agree on the mean and every second moment of the complete free packet history. They give different mean readings on that detector. An extra comparison of the parities at the two ends supplies precisely the missing term. This tests OPH-12 and OPH-14 on a finite record algebra with an explicitly prepared reference.

## 2a · What flows across a link

Use [the executable rule](law.py) on a settled screen. A cell advances its packet clock by receiving one word on each of three sides. Divide each incoming integer by $3^t$ at local triplet $t$. Let $E_i(t)$ be the sum of the three squared normalized words. The outgoing reflection $2J/3-I$, with $J$ the all-ones matrix, preserves this sum since $J^2=3J$. The link signs preserve it too.

For the transfer from $t$ to $t+1$, let $F_{ij}$ be the squared normalized word that j **receives** from i. Then

$$
E_i(t)=\sum_j F_{ij},\qquad
E_i(t+1)-E_i(t)=-\sum_j(F_{ij}-F_{ji}).
$$

This gives an independently checked energy balance for every set of cells by canceling internal transfers. The two receivers identify a transfer by link and ordinal. No common physical duration is assumed. The squares give packet energy in the stated units. Work, heat, momentum and stress of moving matter still need independent detectors.

**Released power.** Use [Screen(0)](screen.py) with the ordinary tree from corner 0. Take the settled signs of seed 321 as a blank opening. Reverse selected tree links *before* each fresh repair. The [tree proof](LOCAL_PROTOCOL.md) ensures the same settled signs and exactly those reversals. The [experiment](balance.py) executes settlement and eight exact exchanges for all 2,048 masks. This balanced family is supplied. No claim about the distribution of seeded openings or the A3 objective follows.

A cell with $d$ reversals has $q=3+d$ launch writes. Compare the energy reconstructed from outgoing words at the three neighbours with $3q^2$ from a [fourth arrival at the cell](REVERSALS.md). They agree for every cell and mask. The blank has total energy 540. Changing either 0–1 or 0–2 adds 42. Changing both adds 90. Disjoint changes at 1–3 and 0–2 add 84. The extra six comes from the squared count at the common receiver. The tests also verify every local continuity equation and reject a one-unit change in a sixth arrival.

## 2b · Which regional entropy

Use only the incident counts in a named region. The reference $\tau$ counts how often each distinct record occurs in the balanced family. It is positive on its observed support. Define the modular reading in bits by $K=-\log_2\tau$. For a changed distribution $p$ on that support the [exact cap identity](../../../Lean/Thermodynamics/CapFirstLaw.lean#L56) gives

$$
S(p)-S(\tau)=\ln(2)\,\Delta\langle K\rangle-D(p\Vert\tau).
$$

Here entropy and relative entropy use natural logarithms. The bound $0\le D\le\sum_r(p_r-\tau_r)^2/\tau_r$ follows from $\log x\le x-1$. Thus the first variation is the modular pairing for every two-sided differentiable variation on this finite support. All changes below use the actual issued records with specified preparation weights. They are exact ensemble comparisons.

* **One cell.** At 0 the counts 0, 1, 2 occur 512, 1,024, 512 times. The cost is $1+(q-4)^2=17+E(0)/3-8q$. At fixed mean q this gives the first-order coefficient $\ln(2)/3$ on the change of packet energy. For a test give multiplicity 9 to preparations where the bits at 0–2 and 0–1 agree and 7 to the others, against 8 each at reference. The mean q stays fixed, the energy changes by $3/16$ and the modular reading by $1/16$ bit. Swapping 9 and 7 reverses both changes.
* **Two cells.** At 0 and 1, let $u=q_0-4$ and $v=q_1-4$. Seven distinct count pairs occur. Only the pair (1,1) has two local preimages. The cost is $2+u^2+v^2-uv$. Applying the same weights to agreement of the **outer** bits on 0–2 and 1–3 preserves both individual distributions, yet changes this joint reading by $-1/32$ bit. The cross term is measurable.

## Three cells and the extra parity measurement

Use the four eligible links on 4–2–0–1–3, with reversal bits $x,y,z,t$. The three cells 2, 0 and 1 can report

$$
d=(x+y,\,y+z,\,z+t).
$$

Given the first bit, each next bit is fixed by the next count. A count 0 or 2 fixes both adjacent bits, hence the whole string. Exactly two strings give (1,1,1), namely 0101 and 1010. The 15 records therefore cost four bits each except for (1,1,1), which costs three.

**One receiver suffices.** Modulo two the packet step returns each word to its sender. Each odd triplet at cell 0 thus contains the launch parities of cells 2 and 1. The next even triplet contains its own. A launch count is even exactly when it is four. The cost is three if all three words are even, four otherwise. In all 2,048 trials the first two triplets and the seventh and eighth agree. A complete first triplet alone can correspond to either answer. This test uses exact integers. The clock starts at release and the pair must start on an odd triplet.

**What a quadratic measurement omits.** Write $(u,v,w)=d-(1,1,1)$. The least sum of squares of four real numbers with adjacent sums $u,v,w$ is

$$
Q=(3u^2+4v^2+3w^2-4uv-4vw+2uw)/4.
$$

Indeed, eliminate the last three numbers in terms of the first and minimize the resulting quadratic. The product of the two outer parities is $P=(2u^2-1)(2w^2-1)=(-1)^{x+y+z+t}$. On the entire feasible support the reading is

$$
K=25/8+Q-P/8.
$$

The two outer parities are available from two lanes of the same odd triplet at cell 0. The quadratic part can be checked independently by the neighbours' first receipts. Here Q is a quadratic statistic, with no physical stress calibration.

**Control with all packet covariances held fixed.** Give each full preparation weight $8\pm P$ instead of 8. This leaves all marginals on fewer than four of the selected bits unchanged. At fixed settled signs every incoming packet is affine in the initial reversal bits at every ordinal. Every product of two such words therefore has unchanged expectation, even at different cells and different times. The [test](test_balance.py) checks all 480 means and all 480 × 480 products through exchange eight using integers. The four-bit parity changes by $\pm1/8$, so the mean modular reading changes by $\mp1/64$ bit. The entropy changes are respectively −0.01866340 and +0.00299745 nats including the relative entropy deficit. A purely quadratic packet source cannot account for this response on this family.

## What this supplies to the theorem

On the balanced reference, retain also which local reversal string gave each count record. The conditional multiplicity $m$ is one or two as above. If choices within each fibre stay uniform, the refined entropy is $H(p)+\langle\ln m\rangle_p=\ln16-D(p\Vert\tau)$. Its derivative vanishes at balance. The separate contributions of the measured count distribution and the multiplicity have opposite derivatives. This is a record identity under a stated preparation. It does not identify a physical area.

The [three-cell table](lean/Regional.lean) and [entropy derivative](lean/HingeTangent.lean) address the finite [bulk and central decomposition](../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L121). The bulk convention uses count entropy. The additional sector term is $\ln m$. The reference and multiplicity come from the prepared masks. The [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2568-L2596) also needs a physical stress, its radial weight, a proper volume and the appropriate trace terms. None of those identifications follows from this count algebra. There is no nontrivial modular clock on the commutative count algebra alone.

The next discriminating measurement is an independent boundary or source comparison on the same four-link variation while a measured proper volume stays fixed. A response determined only by quadratic free packets predicts zero. The count entropy has a nonzero slope. The unresolved question is which records the physical region retains.

Run `python -m model.candidate_laws.hinge.balance` and `python -m pytest -q model/candidate_laws/hinge/test_balance.py` from the repository root.
