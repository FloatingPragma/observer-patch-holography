# A central phase on a matched four-tick comparison

**The same five-level response carries a repeatable phase.** Compare a
vacancy that goes out and returns with one that stays at home during
four payments. Both records restore the prices, loads and signed edge.
At cancellation the detector at 1 distinguishes them. The relative
action rotates all six complex coherences between the triplet and
doublet through $5/18$ radians. The two histories apply the same
unequal attenuation to the five levels.

[Calculation](central.py) · [Receipt](central.json) ·
[Different paths and a remote source](LOOP.md).
From the repository root run

~~~sh
python -m model.candidate_laws.duet.openwave.central
~~~

## 1 · Four questions at 0 and 1

Use the [five-home preparation](CURRENT.md) on L0. Start with a
vacancy at 0, a double at 2, singles elsewhere and blank seams.
Give 0,1,2,4,6 reserve 3.5 and all others 3. Use the law's opening
hand at 0, $e_4$ at 1 and $e_3$ elsewhere. The reserve scale and
the hand preparations are supplied. Match the next four questions
of 0 and 1 on their common contact, both ready throughout.

| History | Four settings | Prices on the vacancy's hand before each question |
|---|---|---|
| Moving | Load 0, 1, 1, 0 | 3.5, 3.5, 3, 3 |
| Reference | Reserve 0, 1, 0, 1 | 3.5, 3, 3.5, 3 |

On the first history the vacancy holds at 0, travels to 1, holds
there and returns. Its hand takes two turns of each sign on port 1.
These turns commute with every score filter because the triplet axis
is $e_0$ and the two other triplet scores agree. The other hand
starts at $e_4$. The opposed turns cancel in each hold and transfer
pair. Each new single reports phase 4 with certainty and stays on
that ray. Sum every work label. On the second history a half of
reserve goes out and back twice.

Let $M_q$ be the ready filter at price $q$ and $D$ the doublet
projector. Remove proposal weights and the other hand's independent
ready probabilities. Up to a scalar phase the two operators on the
vacancy are

$$
 K_{\rm ref}=M_{3.5}^2 M_3^2,\qquad
 K_{\rm move}=e^{i\theta D}K_{\rm ref}.
$$

Only the return crosses a nonblank incoming edge. Its value is +1
and transport is to the lower address. The adjoint link predicts
$\theta=5/18$. The program constructs each two-home map from the
[native branch operators](../quantum/instrument.py), factors out
the observed spectator and checks $K^*K$ against the common filter.
The table calculation obtains the angle independently of substituting
this prediction.

## 2a · Which coordinates do the observers distinguish?

Use the [port comparison](CURRENT.md) with the following changes.

* Before the four questions, take one of 31 words of zero to four
  ready holds at 0 using ports 0 and 5 only. Home 1 is still fresh.
* After the block keep a load question with 0 ready and 1 waiting.
  On the reference also make three comparison tables replacing
  this question by a ready hold on port 0, 1 or 5.
* Next take any of 13 words of zero to two ready holds on all
  three ports, append a hold on port 1, then bring the double
  from 2 to 1. Cancel 0 and 1 at either setting. Keep work label
  1 at home 1 and resolve all five phase answers there. Sum the
  remaining readings. This gives 130 effects.

A hold at 0 uses partner 6, 1 or 4 for port 0, 1 or 5 respectively.
Keep each home's questions up to its last required action. Read
ticks on ready answers only. Consecutive contacts share an endpoint.
Sum unrelated proposals using the remaining participants as in
[the earlier table](CURRENT.md). The required oriented offer has
weight $13/1200$ for load and $1/600$ for reserve before conditioning
on touching those participants. For each block the spectator's
four ready probabilities multiply to $q^2 p^2$ on the moving
history and $q^2 h^2$ on the reference, where $q,p,h$ are doublet
readiness at 3.5, 3 and 4 respectively. These known factors differ.

The program uses joint rates after removing those setting and peer
factors. It checks twenty short and long examples directly against
the executable. Their complete probabilities before the phase answer
range from $9.61\times10^{-28}$ to $3.85\times10^{-14}$ per opening.
These are conditional calculations. The table is reconstructed from
the instrument, with no claim that a sample resolved its small entries.

With the preparations in $R$, effects in $S$ and common additional
ready filter $M=M_{3.5}$, the two tables have the form

$$
 H_0=S\,{\cal K}_{M K_{\rm ref}}R,\qquad
 H_1=S\,\mathrm{Ad}_{\exp(i\theta D)}{\cal K}_{M K_{\rm ref}}R,
 \qquad {\cal K}_A(X)=AXA^* .
$$

Interval elimination certifies 25 independent coordinates on each
side. The filters are invertible. Thus $H_0 v\mapsto H_1 v$ on
their common range is similar to the relative conjugation. Its
trace is $13+12\cos\theta$. The nine triplet and four doublet
coordinates stay fixed. Six complex cross terms rotate. The observed
principal magnitude is .27777778 radians. The orientation uses
the phase convention of the [two-quadrature comparison](LOOP.md).
The same construction recovers all three isolated port conjugations
using the reference tables. Each commutes with this central action.

## 2b · Repetitions and the inferred group

The four questions restore the spectator as well as the classical
records. Any finite number of repetitions has positive probability.
The central action commutes with the common filter. Thus after $n$
blocks the relative angle is $n\theta$. With empty input and output
words and final setting 0 the detector at 1 gives these conditional
probabilities of phase 0 after the stated work tag.

| Blocks | Reference | Moving |
|---:|---:|---:|
| 1 | .088359 | .109014 |
| 2 | .093748 | .117103 |
| 4 | .207131 | .178944 |

The code predicts the repeated readings from the one-block angle and
checks them on the executable. The exact nonzero rational angle in
radians implies a dense central circle by irrationality of its ratio
to $2\pi$. This conclusion uses the exact rule. A rounded measurement
alone would allow a very long finite period.

The [three port argument](CURRENT.md#from-three-settings-to-twelve-inferred-generators)
and [finite pulse proposition](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L756)
give both simple factors in the closure of the inferred port actions.
Adding the measured central direction gives the full conjugation
image of $S(U(3)\times U(2))$. Its kernel on this five-level density
space consists of the common fifth roots of unity. This is a closure
of **relative response maps**. It does not identify a physical global
gauge group, an absolute charge or twelve independently selectable
reversible operations.

## Can a finite history undo the filtering?

The common four-tick filter has singular values .666144, .754840
twice and .924044 twice. Increasing the number of blocks suppresses
the relative triplet amplitude. Even allowing waits, **no nonempty
finite native history on this full hand has a scalar times a unitary
as its branch operator**. Here is the exact obstruction.

Follow the sign through any finite list of questions to its holders,
up to a sharp measurement. Fix the other product preparations and the
complete history. As in the [carried-hand bound](CARRIED_CURRENT.md),
factor out scalar branch weights from other hands. Each port turn,
swap along the path and central link preserves the block norms.
A sharp phase projection ends transmission of the full input.
Before then the operator has form $K_T\oplus zU_D$ with $U_D$ unitary.
Proportionality to a unitary requires $|\det K_T|^2=|z|^6$.

Write $m=2Q$, $X=e^{-1/32}$ and $Y=e^{\gamma/16}$. At every
question the contributions to the two products are

| Reply | Triplet determinant squared | Sixth power of doublet amplitude |
|---|---|---|
| Ready | $X^{3m-4}$ | $(YX^m)^3$ |
| Wait | $(1-X^m)(1-X^{m-2})^2$ | $(1-YX^m)^3$ |

The two exponents defining $X,Y$ are algebraic and rationally
independent. The [Lindemann–Weierstrass theorem](https://encyclopediaofmath.org/wiki/Lindemann_theorem)
therefore gives algebraic independence of $X,Y$. With integer prices
$m\ge6$, the first product is a polynomial in $X$ only. The second
has degree three in $Y$ per question, with nonzero leading coefficient.
They cannot agree on any nonempty list. Forgetting which branch
occurred cannot produce an exact unitary channel either. A unitary
channel has a rank-one Choi matrix, so every nonzero branch in its
sum would have to be proportional to that same unitary.

For FT-CURRENT the [four hypotheses](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L259)
still require faithful reversible settings and physical turns on the
same interface. The finite obstruction leaves approximate control,
a different encoding across several hands and effective descriptions
from matched histories open. The [whole-charge theorem](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L724)
also needs a physical electric generator and colour neutrality.
