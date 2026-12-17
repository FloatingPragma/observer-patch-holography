# A pulse shared by both ends of a guide

[Preparation and records](../row_30/README.md) · [Experiment](end_range.py) · [Simulated counts](end_range.json) · [Independent checks](test_end_range.py)

**2a · Terminal measurements.** Observer 0 (1118) can predict the entire
transmission curve at 1105 from local return frequencies, up to its start
visit. Running the same release from the other end fixes the two starts
at **5 and 7**. Both ends recover the same pulse after alignment. The
shape changes when the electric background changes, even with those
arrival dates fixed.

Add 1597150000 to the names. Use the [registered twelve homes](../row_30/wave.py)
of Level 202 run `20261216-v5-r13952-02`, seed 2026120202 shot 0. The
receipt records the manifest and central digests. Registration checks
enrolment and seven opening reports per home. The three preparations
are supplied isolated follow-ups with the same holds and electric
balances as the guide experiment. Look for a colour 2 among 1s (equal
charge), or the lower 5 among 4s at field setting −1 or 0. All placements
within each arm share the public primary tape. Keep their different
electric registers coherent. Start the same repeating local lists on
fresh copies. Each end counts visits to its sole active link. The
calculations use whole periods, since the later contacts elsewhere
preserve the answer at that end. No elapsed time between visits is
supplied by the opening order.

## Local questions and the opposite end

Write $U$ for one period, $e,h$ for home and its neighbour.
In addition to launching at home, prepare
$(e+u e^{i\theta}h)/\sqrt2$ for $u=1,-1,i,-i$, with a common
unknown phase offset. Ask only for home occupancy at a chosen visit $n=1,\ldots,32$.
For $m_n=\langle e|U^n|e\rangle$, $v_n=\langle e|U^n|h\rangle$, the five
frequencies give

$$
p_n=|m_n|^2,\qquad
C_n=(P_1-P_{-1}-i(P_i-P_{-i}))/2=e^{i\theta}\bar m_n v_n.
$$

Only the first contact affects the home row of $U$.
Unitarity gives $m_{n-1}=m_n\bar m_1+v_n\bar v_1$, hence
$Z_n=p_1p_n+\bar C_1 C_n=m_1\bar m_n m_{n-1}$.
Choose $m_1>0$ by a common frequency shift. The phase of $m_n$
is $-\sum_{j=1}^n\arg Z_j$. The records resolve every factor.
Copying the starting position kills the quadratures and fails the
first-visit check $|C_1|^2=p_1(1-p_1)$.

Form $G_{ij}=m_{j-i}, K_{ij}=m_{j+1-i}$ on $0\le i,j<32$,
using conjugation for negative indices. Whiten the resolved range
with $W^* G W=I$. The first column of $W^*G$ and the translation
$W^*K W$ realize the launch and step in this basis. With sampled
rates normalize the launch and take the unitary polar factor of the step.

**Why this predicts the other end.** On a path of $N$ placements
each link acts once per period with nonzero hopping. The earliest
forward visit $f$ is one plus the number of drops in consecutive link
slots. Reverse drops complement them, so $f+g=N$. Earliest paths
are unique. For the far home $b$, the overlaps
$\langle b|U^j|e\rangle$ vanish for $-g<j<f$ and are nonzero at
both boundaries. Those $N-1$ consecutive powers are independent.
A shorter recurrence would keep all powers orthogonal to $b$.
Including the next power gives rank $N$.

Shift all vectors by $U^{g-1}$. The far detector becomes the
one-dimensional orthogonal complement of $e,Ue,\ldots,U^{N-2}e$.
The forward probability at $f+k$ is the squared distance of
$U^{N-1+k}e$ to their span. Reverse at $g+k$ uses $U^{-1-k}e$.
Reflection of indices about $(N-2)/2$ conjugates the Gram matrix,
preserving that distance. This gives the same pulse at every age.
The construction assumes one mobile tag and a closed path sector.
Under stationary unitary evolution and the two-site home row, the data
lower-bound the number of coherent modes. A longer path would require
additional modes beyond the registered twelve.

## Counts, errors and clock check

Use $2^{36}$ simulated trials per home frequency through visit 32.
For transfer launch sharply from either end and ask only at the other
end, with $2^{22}$ trials per frequency through visit 48. For 768 banks
Hoeffding and a union bound give simultaneous errors $1/80000$ and
$1/625$ except with probability below $10^{-6}$, assuming independent
shots and calibrated detectors and launches. For home error $\epsilon$,

$$
 |\delta Z_j|\le r_j=\epsilon[p_1+p_j+\sqrt2(|C_1|+|C_j|)]+3\epsilon^2 .
$$

Use measured quantities on the right. Add the angle errors
$\arcsin(r_j/|Z_j|)$ from visit 2, multiply by $\sqrt{p_n}$ and add
$\sqrt{p_n}-\sqrt{p_n-\epsilon}$ to bound each moment error.
The maximum Gram row error stays below .066. A separate integer
certificate rounds entries to $10^{-8}$, bounds the total operator
error by .1 and checks strict positive diagonal dominance of
$V^*(G_{\rm rounded}-.1 I)V$ on twelve trial columns. Thus all arms
require twelve modes, or eleven links under the path premise.

Use just forward visit 11 and odd reverse visits 1 through 21 to find
the unique shift $g-f=2$. Every other even candidate misses by
over .0119 against .0032 allowance. Independent link order gives
the same starts. The other 84 transfer frequencies per arm check
the local prediction. Maximum observed misses are .000307, .000487
and .000304 respectively, rounded up. Add .0016 for sampling of
the held rates. This is a test at those dates, without a uniform
conditioning claim for later forecasts.

**A second test reusing the held records.** Allow an unknown positive
integer stride and an unknown offset. Forward visits 11–13 match only reverse
13–15 among 552 triples through 48. Every other triple misses by
over .0081. For eight observations beginning at forward visit 11,
permit either side to skip visits at a constant integer stride.
All five possible forward strides match only the same reverse stride
starting at 13. Other choices miss by over .0199.

There is an exact all-age check for the colour pilot. Strip the common
electric phase. Put $D(z)=\det(I-2zU)$. The numerator of
$\langle b|(I-2zU)^{-1}|e\rangle$ over $D$ starts at degree $f$.
Expansion at infinity starts at $z^{-g}$, so the numerator ends at
degree $N-g=f$. The first hit crosses eleven half-probability links.
Thus both aligned probabilities at age $n\ge0$ are
$2^{-11-2n}|b_n|^2$ for $1/D=\sum b_n z^n$.

The [integer recurrence check](test_end_range.py) obtains Gaussian
integer coefficients of $D$ from the three contact layers. Modulo 32
the twelve coefficients of $1/D$ starting at 12 repeat at 44,
so all later residues repeat with period 32. No $b_n$ vanishes
modulo 16. The exponent of 2 dividing its squared norm is at most 7
and is fixed by the residues. Indeed after removing at most three
common factors of two, the norm is odd or twice odd. Equal probabilities therefore require
age difference at most three. Eight matched samples at strides $a,b$
force $7|a-b|\le6$, hence equal strides. For three consecutive
forward ages the same argument gives $2|1-b|\le6$. Checking exponent
equality and squared norms after clearing powers of four modulo 32
leaves only identical ages and stride one. Forward starts 0–46 suffice
by periodicity. This proof uses exact probabilities. Finite counts
give no uniform separation at unbounded ages.

## A spatial control and its limits

**2b · Separate marked copies.** Launch the colour pilot from either
end. On fresh copies ask once at an interior appointment and later at
the sender. Keep every outcome. At 1119, 1117, 1114 and 1115 the first
joint yes takes 1, 2, 3, 4 extra sender visits from the left and
10, 9, 8, 7 from the right. Exact path counting checks each front.
For $d$ links the probability is $2^{-2d-1}$, including one stay.
These are computed probabilities outside the sampled banks.

Allow endpoint gains $\alpha,\beta>0$, endpoint constants $A,B$
and arbitrary mirror waits $t_j$ shared across approach directions.
An additive round trip with per-link costs $J_i$ would satisfy

$$
\alpha j=A+t_j+\sum_{i<j}J_i,\qquad
\beta(11-j)=B+t_j+\sum_{i\ge j}J_i.
$$

Subtract endpoints and difference adjacent mirrors. Links 1, 2, 3
must all cost $J=(\alpha+\beta)/2$. In 14 of the
[28 World views](../world/frames.py) the displacements of links 1 and
3 are zero and $2e_y$. In the others they are $-e_y$ and $3e_y$.
This excludes any homogeneous positive norm on those coordinates plus
a common per-contact time. With at most $\delta$ visit error per
reading, $|J_i-J|\le2\delta J$, so the norm of $e_y$ could be at
most $2\delta J$ in that model.

An unread position copy after each layer preserves both fronts but
reduces forward visit 8 below .0063. Uninterrupted charged records at
the same visit give .379 and .220. Changing the field alters the shape
beyond any shift of up to ten visits. The matched transfer thus tests
coherence and a common visit count. Proper durations, light propagation,
direction-independent mirror waits in a physical apparatus and the
[radial](../row_26/RADAR.md) or [angular](../row_26/THREE_ARC.md)
identifications require further comparisons.

Run `python -m model.candidate_laws.reciprocal_seam_v5.openwave.row_27.end_range`
and `python -m pytest model/candidate_laws/reciprocal_seam_v5/openwave/row_27/test_end_range.py`
from the repository root.
