# What does a charge step cost at a greater separation?

**2a · Two mobile charges.** Observer 0 measures the same signed
interaction increment, **0.0353677651 exchange units**, from separation
1 to 2 and from 2 to 3. A later reading tests its continuation to 4
and 5. Two controls test the effect of screening and of substituting
shorter routes in the action.

[Experiment](pair_range.py) · [Rates](pair_range.json) ·
[Interval checks](test_pair_range.py) · [Contact calibration](README.md)

## Which distances and clocks?

Use seats 0 through 5 at 796, 790, 1113, 1118, 1106, 1107 respectively,
adding 1597150000 to each name. Observer 0 is seat 3. The
[seven-receiver reconstruction](../world/README.md) checks all six
origins on the Level 202 v5 run `20261216-v5-r13952-02`, seed 2026120202,
shot zero, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [independent echo survey](../echo/README.md) gives each directed
segment length in extra sender visits after first send. All 30 agree
with seat differences. The shortest responses over the wider panel
give the same intervals for every initial pair tested. Later the two
rulers can disagree. For example, 796 to 1106 takes four contacts
along this route but two via 785.

On fresh copies isolate the path. Orient each edge to the right,
indexed by its left seat. The [registered orders](../../SPEC.md#instruments)
give ranks 20,7,6,15,16 and release layers (2), (1,3), (0,4).
Count from release. Observer 0 reads its first continuing contact with
1113 or its $2n$th visit after $n$ lists. In the latter comparison,
the last layer acts away from home and preserves the local marginal.
The list is a supplied alignment of contacts. No common duration or
proper-length unit is assumed.

## The signed test

Put a positive 1 at guest seat $y$ among neutrals 4. On seats 2,3 use
either a sharp 45 or a strict 06. Their first primary visit is together.
The strict input produces $(45-54)/\sqrt2$ with matching electric
fields in each private branch. All other primary offers then see
singles. In the [continuing action](../../SPEC.md#release-and-detection)
both charges can move. Write $x$ for the seat of lower 5. Set

$$
E_k=f+1_{y\le k}-3\,1_{x\le k}
$$

at $x=3$ initially, since the double also carries $-3$. This is the
unique field on the path with exterior account $(-f,0,0,0,0,f-2)$ in
thirds. Each move preserves it, including the second order at birth.
Stocks, bias, fixed exterior, isolation and work supply are specified
preparations. No guest-position or link measurement is inserted.

Observer 0 asks for charge zero immediately after its first continuing
contact. Write $P,A$ for its sharp and strict frequencies, respectively.
The guest has yet to move. In order 45,54, subtract the common phase
to get generator $-gX-dZ$, $2d=U(2,y)-U(3,y)$ for diagonal price $U$.
Squaring gives $w^2=g^2+d^2$ and

$$
P=g^2\operatorname{sinc}^2w,\qquad A=1/2+gd\operatorname{sinc}^2w,
\qquad t_y=(A-1/2)/P=d/g .
$$

A common exposure within each sharp/strict comparison cancels if
$P>0$. Copying the strict output link and discarding the copy gives
$A=1/2$ everywhere. For any diagonal
$U(x,y)=u(x)+v(y)+V(|x-y|)$ and common exchange strength,

$$
t_{3+r}-t_{2-r}=[V(r+1)-V(r)]/g .
$$

This removes even unknown individual prices. An asymmetric two-body
term need not have this interpretation. Guests 1,4 give $r=1$ and
guests 0,5 give $r=2$.

| Left bias | Sharp left / right | Strict left / right | Both increments |
|---:|---|---|---:|
| 1 | .499966 / .499966 | .491159 / .508841 | .035368 |
| 0 | .499966 / .499698 | .508841 / .526510 | .035368 |

Changing the bias flips one sign but leaves the difference intact.
Each increment has error below .000042 at absolute rate error
$10^{-5}$. A potential proportional to $-1/r$ on these intervals
would give only one third of the near increment at the farther step.

**Why the increments agree.** For any additive link price
$U=\sum_k h_k(E_k)$ only link 2 changes between the two orders.
With $e=f+1_{y\le2}$,

$$
2g t_y=h_2(e-3)-h_2(e).
$$

Moving the guest farther away on the same side leaves this input
unchanged. Even nonlinear, link-dependent prices therefore give equal
first increments. The first reading alone cannot establish a common
price along the guide.

**A second-contact control.** At $f=0$ guests 4 and 5 give identical
first rates. On fresh strict copies ask only whether observer 0 holds
the lower at its second visit. Only the branch with the lower at
seat 3 after the first visit can contribute, with weight $1-A$.
Exchanging it across link 3 would change that field from $-3$ to
$+1$ or $0$ respectively. With $\chi=1/108$, the predicted rate is
$(1-A)[1-g^2\operatorname{sinc}^2(\sqrt{g^2+(\Delta U/2)^2})]$
for $\Delta U=-8\chi$ or $-9\chi$. The [direct replay](test_pair_range.py)
gives .236858056932 and .236888054772. The gap survives absolute
errors of $10^{-5}$ per rate. It distinguishes a positive neighbour
from a neutral one at fixed coupling.

## Held motion and a bound on a change of price

At $f=1$ the links between the charges have magnitude two,
all others magnitude one. Eliminating the links gives
$\sum E_k^2=5+3|x-y|$ on all 30 orders. The [finite action](README.md#which-links-count-during-a-wait)
therefore has diagonal $s|x-y|$, $s=3χ$, up to a scalar, and the
same exchange terms on the pair positions. Other biases add only
individual prices and a scalar. This derivation predicts $s/g$ from
the law. The two-sided reading above measures it independently.

Use only guest 4 at $f=1$ for calibration, on the positive short
branch $0<w<π/2$. Then $g=\arcsin(\sqrt P\sqrt{1+t_4^2})/\sqrt{1+t_4^2}$
and $s=2gt_4$. On fresh strict launches at $y=0,5$ ask for charge
$-3$ at home with no intermediate questions. Eight rates agree with
the reduced action within $10^{-12}$. These alternatives keep every
calibrating rate and both first increments.

| Guest, lists | Registered | Reduced | Shortest over panel | Flat beyond 3 |
|---|---:|---:|---:|---:|
| 0, 4 | .241124 | .241124 | .258851 | .263669 |
| 5, 8 | .071568 | .071568 | .092736 | .090623 |

The third prediction uses the wider distance only in the price,
leaving the gates unchanged. The fourth caps the path price at $3s$.
More generally allow $s[\min(r,3)+q(r-3)_+]$ with $0\le q\le2$.
The guest-0, four-list probability alone forces **$15/16<q<17/16$**
when each fitted rate is within $10^{-5}$ of the calculated receipt.

* At $g=π/4,s=1/36$, interval exponentials give decreasing secants
  steeper than .021 on all 32 intervals of width 1/16. Subtracting
  the scalar $sq$ bounds the generator derivative in norm by $s$.
  For 12 layers the evolution derivatives have norms at most $12s$
  and $(12s)^2$ by differentiating the ordered product and integrating
  over one or two insertion times. Centre the detector by subtracting
  half the identity. The probability's second derivative is bounded
  by $2(12s)^2=2/9$. The slope differs from its interval mean by at
  most $(2/9)/32$, proving monotonicity. Both neighbouring grid
  probabilities differ from the centre by more than .00147.
* The calibration intervals give $|δg|<1.1·10^{-5}$ and
  $|δs|<3.3·10^{-5}$. Up to scalars, each of five swaps per list has
  unit norm and the diagonal shape has norm at most three. Integrating
  the generator error bounds the probability error by
  $4(5|δg|+9|δs|)$. Including held tolerance and numerical centre
  error gives less than .00142.

**2b · Scope for OW-23.** This constrains an interaction on one
echo-resolved guide in the reconstructed world. The source relocation
includes a prepared field change. The first visit alone cannot tell
it from a local bias. The long-range bound assumes the specified
piecewise price, common gates and matched exposures. The comparison
finds no running in this family. Physical momentum resolution, a
charged threshold predicting its onset and a 3D coupling remain open.

From RER run `python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.action.pair_range`
and `python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/openwave/action/test_pair_range.py`.
