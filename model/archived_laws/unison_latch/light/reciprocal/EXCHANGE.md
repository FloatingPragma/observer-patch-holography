# What can a reciprocal contact conserve?

**Home 8's first contact preserves the sum of two Spindle generators.
The immediately preceding contact of its partner can change that sum
even when no load moves.** This follows from the ports and recorded
offers of [Latch L1 202612929](STATIONARITY.md). It constrains the
proposal that the sum is a closed energy. The clock generator is
supplied. The records establish no conversion to physical energy.

## 2a · Which distinctions survive a quiet encounter?

Read the [fixed-histogram tapes](reservoir.npz) with the
[receipts](reservoir.json.gz) and [arm order](reservoir.py).
Compare `9/0/0/0` with `9/0/0/1`. Only the two offers at 61 on
write one are interchanged at input. Both homes have one unit,
so 8 records 40 in both cases. Every home's words, visits and
analyser settings agree through the first two active writes.
All first detector signs agree.

| Delivered reading at 8 | Ordinary | Reversed |
|---|---:|---:|
| First words in visit order | 40, 28, 12 | 40, 28, 12 |
| Second component at corner 12, write one | −2.42592666 | −0.47375176 |
| Detector on write one | + | + |
| Detector on write two | + | − |

The cases start at rows 0 and 6 of the concatenated tapes. Compare
`rate[0,12,1]` with `rate[6,12,1]` and `hand[1,8]` with `hand[7,8]`.
The latter difference is the only changed sign on write two.
This retrospective comparison uses common draws, so it gives no
frequency estimate. Both the initial link and the port pulse depend
on the offers. The loop readings already separate the cases before
the later sign. The [reset](../../../unison_knot/memory.py#L97)
at the first read prevents attributing the next sign to uninterrupted
travel of that hand.

Thus [sufficiency for the mixture weight](DEDUCTIONS.md) leaves a
separate prediction problem. Replacing the actual quiet offer sign by
an independent fair draw preserves the one-contact word distribution.
It loses the association with the loop response unless the same
distinction is retained elsewhere. This does not select a ball entropy.

## 1 · A finite implication for a closed pair

Use common energy units. Let $U:i\to j$ align the two equal-dimensional
hand spaces and let $A=K_i$, $B=U^\dagger K_j U$ be the local Hermitian
generators in frame $i$. Assume fixed generators, no work or recoil,
and conservation for all joint inputs. A tomographically spanning set
of inputs suffices for equality of the two expectation functionals.
For the **assumed** partial swap $V=\cos t\,I-i\sin t\,S$ in that frame,
where $S$ exchanges factors and $\sin t\ne0$, put $H=A\otimes I+I\otimes B$.
Then

$$
 V^\dagger H V=H
 \iff [H,S]=0
 \iff (A-B)\otimes I=I\otimes(A-B)
 \iff A-B=cI.
$$

The last step takes a partial trace. Conversely any common generator
up to scalars works. In particular all aligned additive gauge generators
are conserved by this gate. The norm of the defect is exactly
$|\sin t|[\lambda_{\max}(A-B)-\lambda_{\min}(A-B)]$ in operator norm,
since $V^\dagger HV-H=V^\dagger[H,V]$ and right multiplication by
$S$ preserves that norm. A nearly idle gate tests little.

For a fixed random mixture of unitaries, conservation of the average
observable $H$ for all inputs already gives conservation by each
positive-weight branch. The weighted sum of
$\|V_b^\dagger H V_b-H\|_{\rm HS}^2$ is then zero by expansion.
Postselection, changing clocks, measurement and reset need their own
balance. One prepared mean cannot establish this operator identity.

**Gauge assumptions.** The [gauge theorem](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L381)
forces a local Lie algebra from the twelve faithful, reversible,
closed answers and implementation of proper turns. Passive changes
of basis conjugate the apparatus, clocks and links too. Requiring
an aligned gate with fixed apparatus to commute with every
$g\otimes g$ in $S(U(3)\times U(2))$ is an additional symmetry.
Even that permits separate phases on the symmetric and antisymmetric
parts of each like-block pair and mixing of the two equivalent
triplet–doublet orders. Requiring the larger diagonal $U(5)$ symmetry
on two fundamental hands gives just the symmetric and antisymmetric
phases, hence a partial swap up to phase. Indeed, commuting with
diagonal phases preserves each unordered pair of basis labels.
Permutations then force a common scalar on identical labels and a
common combination of identity and swap on distinct ones. Rotating
one basis vector into an equal superposition of two identifies the
scalar with the symmetric eigenvalue. Gauge forcing alone makes
neither choice.

**Paths.** The traceless part of a conserved generator transports by
conjugation. Thus any closed comparison path with identified endpoint
clocks has holonomy commuting with that generator. Irreducible triplet
holonomies force a scalar there. For the [Spindle clock](../../../unison_spindle/law.py#L17)
$G=(I_3-n_1n_1^T)\oplus\rho I_2$, $\rho=(3+\sqrt5)/2$, a single
holonomy moving the axial line already contradicts this fixed clock.
A gap between the two blocks can survive. Use actual transport maps
and comparable clocks, including any time evolution between visits.
A ring of available links, a reset or mutually exclusive histories
cannot by themselves supply a closed comparison.

## 2a · Apply the complete coherent operation

[Latch](../../law.py#L31) uses opposed turns $P,P^\dagger$, a conditional
doublet-pair sign and either no swap or a full swap across the incoming
link. The sign commutes with these block clocks. With transfer, the
forward and reverse maps in the supplied frames are $UP$ and
$U^\dagger P^\dagger$. Check both maps separately. They need not be
inverses. With no transfer each local turn must preserve its own clock
for the pair to conserve the sum on all inputs.

On the first write the link and pulse use the same [port](../../../chime/ports.py).
The [faces](../../../chime/sphere.py#L12) of 8, 9 and 11 are
$(0,12,14),(1,18,12),(12,18,14)$. The [colours](../../../unison_weave/law.py#L17)
of vertices 12, 14 and 18 are 1, 3 and 2. Hence 8–11 uses port 1
and 9–11 uses port 5. The first commutes with $G$ for every angle.
The second mixes the axis with its complement.

Here are conditional predictions in units of $G$ before any read.
Both homes at 63 receive the same [opening hand](../../../unison_weave/law.py#L66)
and free turn. Write $n=n_1$, $z=e^{-i\pi(I-nn^T)/6}e_0$ for its
normalized triplet and $P_5$ for the triplet ray projector of port 5.
Set $a=n^T z$ and $b=n^T P_5z$. The triplet has weight $1/2$.
For a turn of angle $u$, the axial amplitude is
$a+(e^{iu}-1)b$, so the one-hand change is

$$
 D(u)=\tfrac12\big[|a|^2-|a+(e^{iu}-1)b|^2\big].
$$

At 63 the ordinary offers are 2.108240701670898 and 2.162875379305808.
Let $d$ be their signed half-difference, $x$ their mean,
$\beta=d/\sqrt3$ and $\alpha=\beta\sqrt{1+1/(x^2+d^2)}$.
The [powered entrance](../../../unison_clasp/law.py#L26) gives
$\alpha\simeq-0.01741491$, $\beta\simeq-0.01577167$ radians.

* In the ordinary case both are single. There is zero transfer.
  The opposed pulses change the pair mean by
  $D(\alpha)+D(-\alpha)=2(1-\cos\alpha)(\Re(a^*b)-|b|^2)
  \simeq-8.158\times10^{-6}$.
* For 8 to record 28, the vacancy initially at 9 must pass to 11
  and then to 8. The offers at 63 are reversed. Home 11 receives
  the hand from 9 turned by $-(\alpha+\beta)$, including the
  link. The next transfer at 61 preserves its $G$ reading.
  Thus the predicted change at 8 is $D(-\alpha-\beta)\simeq-0.00219235$,
  opposite to the change at 11 during 61. Words 30 and 40 give zero
  local change at 8. The mean over this panel is $qD(-\alpha-\beta)/4$.

For the supplied faithful reference proportional to $3^{-G}$ multiply
these changes by $\ln3$ for modular units. These are deductions from
the declared instrument, with no intermediate energy measurement.
The separate [922 comparison at 24 and 62](README.md) tests placement
of the free phase on that opening.

## 2b · Where can the work go?

The [radial loss](../../../unison_clasp/README.md) $(2mf+f^2)/12$
balances the central electric kick alone in the specified units.
It is zero at the ordinary 63 encounter. The [link update](../../../unison_loom/connection.py#L79)
also has a loop force and drift. At fixed offers, loads and incoming
links these outputs are independent of the incoming hands. A fixed
extra payment cannot offset a nonzero hand defect for **every** input.
That would require $V^\dagger HV-H$ scalar, and its trace is zero.
This argument concerns a unitary hand step and an additive balance.
It leaves open restricted preparations, interaction energy and a
work source that responds to the hand.

The first missing comparison is an independent calibration linking
the phase generator to a conserved transfer. Keep a driven clock
as the control. For the same offers and load words at 63, identify
two accessible hand preparations with different predicted $D$ sums.
A closed account must predict an opposite change in a separately
read payment, including any cost of the reference and reset in the
chosen interval. The existing radial reading predicts no such change.
Establish access to both preparations and to that payment before
interpreting a loop or an entropy slope as gravitational stress.
