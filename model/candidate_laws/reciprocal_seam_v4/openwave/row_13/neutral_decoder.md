# Can a neutral fragment escape the charge and price checks?

**Yes.** Two launches of each full nine give the same charge reports and
the same distribution of active price at every visit through write nine.
The chance of one upper across a three-vacancy gap ends at **.557138 or
.380362**. A terminal exchange-sign test resolves this difference without
a detector distinguishing a neutral upper U from a vacancy. On the
original two low lines that test recovers **any** terminal stock event
within .067 on N and .095 on P, uniformly in the chosen stop.

[Receipt](neutral_decoder.json) · [Decoder](neutral_decoder.py) ·
[Exact small instruments and local replay](test_neutral_decoder.py)

## 2a · What to record

Use the [456 mobile holders](charged_watch.md), places 0…455 from
1557807085 to 1557806862. Level 202 radius 7,904, release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`,
supplies the wiring. These are prepared follow-ups. Keep 1557807087
parked with U on N or lower L on P, incoming cut 0 or −3 in thirds,
zero exterior, parked faces and all electric writes. Match continuing
records from before A, counting waits in the seven-visit order. Stop on
fresh copies with no earlier readout. Each inventory has six positives C,
three weak members including m = 1 or 2 uppers respectively, and 447
vacancies.

* Resolve just the charge at every seat. Keep the M = 447+m zero-charge
  seats coherent between U and vacancy. Choose a uniformly random maximal
  matching of these seats. Read the [exchange signs](neutral_survival.md)
  of its disjoint pairs. Supply phase-calibrated whole exchange routing,
  reciprocal writes, sign readout and return of the intervening records.
  Their costs and clocks are separate from release.
* Count the fraction with exactly m odd pairs. On such trials let
  \(x_i\) mark an endpoint of an odd pair, \(l_{ik}\) mark membership in
  the **same** odd pair. For each candidate set of U positions use weight
  \[
  c_i=x_i-1/M,\qquad
  c_{ik}=x_ix_k-l_{ik}-
  \frac{x_i+x_k-l_{ik}}{M-2}+\frac2{(M-1)(M-2)}
  \]
  for N or P respectively. Sum the weights over candidates satisfying
  the chosen event given the measured charges. Average over accepted
  trials across all charge layouts together. Equivalently score zero on
  misses and divide by the full acceptance frequency.
* Weights sum to one. The positive part sums to at most 2 on N and 5 on
  P (four cross pairs plus the constant terms). For a fixed event and
  n independent accepted trials, the probability of sampling error above
  ε is at most \(2\exp(-2nε^2/81)\) by the common range [−4,5]. Add
  preparation, acceptance and instrument uncertainties when applicable.

## 1 · Why it works at any stop

Use the [upper removal map](free_sector.md) B summing over erasure of
one U. It intertwines each swap with its electric write, and all electric
waits, since vacancy and U have the same charge. Thus the projector H
onto its kernel commutes with the release and charge readout.
Simultaneous odd signs force one U per odd pair. With m such signs their
alternating vector lies in H, so the accepted effects only see H.

Fix a charge layout in H and normalize. Coefficients below can be vectors
including arbitrary spectator information. For one U the vectors
\(ψ_i\) sum to zero. Twice the odd probability on ij is
\(D_{ij}=\|ψ_i-ψ_j\|^2\), so
\(D_i=\sum_{j\ne i}D_{ij}=M\|ψ_i\|^2+1\).
Each edge occurs with chance \(1/(M-1)\). Acceptance is
\(γ_N=M/[2(M-1)]\), giving conditional mean \(D_i/M\) for \(x_i\).

For two U use symmetric coefficients \(ψ_{ik}\), zero diagonal and
zero row sums, normalized over unordered pairs. Put
\(p_{ik}=\|ψ_{ik}\|^2,\ p_i=\sum_k p_{ik}\). Now
\[
D_{ij}=\sum_{l\ne i,j}\|ψ_{il}-ψ_{jl}\|^2,\quad
D_i=(M-2)p_i+2 .
\]
A specified pair occurs with chance \(1/M\). Given its odd result
the remaining odd-sized set has one U with coefficients summing to zero.
The chance of a second odd is 1/2 by the one-U sum with each remaining
edge sampled at rate \(1/(M-2)\). Hence the joint rate of acceptance
and odd ij is \(D_{ij}/(4M)\). Summing counts each acceptance twice,
so \(γ_P=(M-1)/(4M)\). The conditional means of \(x_i,l_{ik}\) are
\(D_i/(M-1),D_{ik}/(M-1)\).

Two specified disjoint edges ij and kl occur with chance \(1/[M(M-2)]\).
Four times their joint odd probability is
\(\|ψ_{ik}-ψ_{il}-ψ_{jk}+ψ_{jl}\|^2\). Sum over l distinct from
i,j,k to get \((M-2)\|ψ_{ik}-ψ_{jk}\|^2+D_{ij}\), then over j
distinct from i,k to obtain
\[
(M-2)(M-1)p_{ik}+D_i+D_k-2-D_{ik}.
\]
Divide by \((M-2)(M-1)\) for the conditional mean of
\(x_ix_k-l_{ik}\). Substitution gives exactly \(p_{ik}\).

The gains are independent of charge layout. With leakage p outside H
the acceptance is \(γ(1-p)\), and the decoder returns the distribution
for normalized projection onto H. Project a purification to see that
the total variation error is at most \(\sqrt p\).

On either [original low pair](free_pair_gap.md) at 446…455, U and one
vacancy occupy the m+1 available neutral places in an equal sum per
charged layout. Thus \(\|Bψ\|^2=2m\), and on P
\(\|B^2ψ\|^2=12\). On N, \(BB^*=M\). On P,
\(BB^*=(M-2)I+\mathbf1\mathbf1^T\). Inverting on the erased
space gives leakage \(2/M\) or \((4-6/(M-1))/(M-2)\), preserved
for every coherent input or mixture. Acceptance is .49888 or .24722
approximately. The bounds are for the ideal preparation.

**Failure control.** At a fixed N charge layout put U uniformly on the
first or last 224 neutral seats. These give opposite certain position
answers. Reflection \(I-2H\) exchanges the inputs and commutes with
the visits, charges and signs. Every such record agrees, acceptance
falls to \(γ_N/2\), and the decoder returns 1/2 for either half.

## 2a · An opening at matched active prices

For the phase test change the supplied launch. Put one U on
\[
(|440⟩-|441⟩+σe^{iπ/4}(|445⟩-|446⟩))/2,\qquad σ=±1 .
\]
At 447…455 prepare C C C L vacancy C C C L on N. On P replace the
L-vacancy pair by the antisymmetric U-vacancy combination. Both inputs
lie in H. For the [three initial tags](mobile_nine.md) one may project
the two colour determinants on positive ranks 135 and 246 onto even
pairs 12,34,56 and normalize. The 112233 component survives. The two
phases agree in every sharp launch probability.

Ask for one U in 0…442, vacancies 443…445 and all other eight at 446 or
above. This is a particular partial separation event. Observer 1557806157
at 442 and 1557806159 at 443 share the deciding contact. The links
starting 439…448 have letters C D C B A B C D B A. Through A8 the two
lobes cannot cross the 442–443 cut. It was empty on B2. From 447 the
earliest arrival at 446 is D4 and at 445 is C10. Consequently one U on
the left at B9 suffices for the whole event.

With \(a=(1-i)/2, b=(1+i)/2\) the neutral stay and swap amplitudes,
the only incident terms on that link at B9 are
\[
x=-b/2\quad(441→442\text{ on C3}),\qquad
y=σe^{iπ/4} b^2/2\quad(445→444→443\text{ on B2,A8}).
\]
They multiply the same normalized remainder, since neither path touches
the other eight and all electric writes agree. Before B9 every active price projector on the incident support preserves
the number of members to the left, including on the empty B2 link. At B9 the
exchange projectors on the link have cross term proportional to
\(\Re(\bar x y)=0\), including in coincidence with any disjoint
active prices. Summing over their degeneracies gives identical full
active price laws at each visit and hence identical mean switch costs
through entry to B9. Charge reports also agree, as both alternatives on
this link read zero charge. These are separate terminal marginals.
No repeated intervention, common pathwise work or equal preparation
cost is assumed.

The outgoing left probability is
\(1/2-|x|^2+|ax+by|^2=15/32+σ\sqrt2/16\), up from or down from
1/2. The gap is already present in part of the launch, so this tests net
transfer across its threshold. Erasing the relative phase gives 15/32. The small native replay
checks the local crossing with one charged spectator at both field
entries. The path argument handles the other seven members.

This transfers terminal fragmentation probabilities and their joint
charge records. It gives no bound on how often the original low lines
break up without measuring the sign frequencies. Neither a permanent
escape, persistence of colour tags after release, nor an intrinsic mass
difference follows. The immediate check is the terminal sign comparison
on the two original lines against a separate direct occupancy count.

Run from the repository root with
`python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.neutral_decoder`.
