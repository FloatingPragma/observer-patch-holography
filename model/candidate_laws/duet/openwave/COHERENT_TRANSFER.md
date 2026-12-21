# A three-level signal on a selected route

**On one selected route, a two-level memory with arbitrary classical
flags cannot reproduce the calculated receiver probabilities.** The
test gives a transport fidelity of .988220, compared with a bound
of .75. It requires known preparations and a trusted response at
the receiver. The selection probabilities are too small to claim a
practical sampled test.

[Instrument](coherent_transfer.py) · [Joint probabilities and prediction](coherent_transfer.json)
· [Two-level sampled test](DELAYED_CHOICE.md). Run
`python -B -m model.candidate_laws.duet.openwave.coherent_transfer`.

## 2a · Sending and receiving

Prepare the [circuit opening](CIRCUIT_MEMORY.md) with vacancies at
0 and 3, doubles at 1 and 10, singles elsewhere and blank edges.
Give 3 price 4 and other homes 3. All other hands are $e_4$. At 3
use the three triplet coordinate rays and the nine rays with entries
$\exp(2\pi i(aj^2+bj)/3)/\sqrt3$ for $a,b,j=0,1,2$.
The index of the preparation stays with the sender.

On each participating home's list require consecutive questions
from the opening through its last specified comparison. First
cancel on 0–1 at setting 0. Transfer a half from 1 to 0, then
from 0 to 4. Move the vacancy from 3 to 4 to 0 with settings 1
and 0. Release face 0 to 0. Transfer a half from 0 to 6.
Require all ready and work 3 and phase 4 for every new single.
The traveller's four ready filters on this path have prices
4, 3.5, 3 and 4. With $K_q$ the ready amplitude and $U_p$ the
positive turn at port $p$, its operator up to a common scalar is

$$
A=K_4 K_3 U_5 K_{3.5} U_1 K_4,\qquad U=U_5 U_1.
$$

At the receiving cut 0 has price 3.5. Home 6 has 3.5 and 4 has
3. Call the funded neighbour active. Each word applies the
following additional questions.

* `n` asks the inactive neighbour to pay 0. The donor is empty.
* `0` uses neighbour 6 and `5` uses 4. If necessary, move the
  half from the active neighbour to 0 and then to the requested
  neighbour. Compare loads at setting 0. The vacancy stays at
  0 and undergoes the negative port turn.

Require all these questions ready. End every word with a reserve
offer from 4 to 0 and score only 0's ready answer there. Divide
the joint probability by the [address probability](ring_locality.py)
and the calibrated probabilities of the additional partner answers.
All launch losses remain in the readings. The address calculation
sums compatible orders of disjoint questions. Full joint
probabilities range from about $10^{-30}$ to $10^{-17}$ per
opening under the lottery.

## 1 · What the receiver can recover

Each effect reads the nine real coordinates of a triplet density
matrix and one upper-block weight. Unobserved cross terms between
blocks do not enter. The empty word followed by `nnnn`, `0000`,
`55`, `0nn`, `nn`, `5n`, `nn00`, `05` and `n5` gives ten
independent rows. The [interval calculation](current.py) at 45
decimal digits checks each elimination pivot excludes zero. Inverting
these rows predicts `50` for all twelve inputs within $10^{-12}$.
The field `measured` holds the direct numerical replay of this last
setting. No frequencies were sampled. The recovered trace agrees
with launch acceptance for each input. The upper weight vanishes.

## 2b · Bound on what crosses the cut

For input projectors $\rho$, sum the overlaps of the unnormalized
outputs with $U\rho U^\dagger$ and divide by the sum of output
traces. The twelve projectors obey
$\sum \rho\otimes\rho=I+\mathrm{Swap}$. Summing over $a,b$
retains pairs with equal sums and equal sums of squares modulo
three, hence the same unordered pair. The three coordinate rays
restore the second copy of each repeated pair. For channel
operators $A_j$ this gives

$$
F=\frac{1+\sum_j|\operatorname{tr}(U^\dagger A_j)|^2/
                  \sum_j\|A_j\|_F^2}{4}.
$$

Here the operators land in the triplet. With additional leakage
the first term in the numerator can only decrease. For rank at
most $r$ on every branch, Cauchy–Schwarz on the nonzero singular
values gives $F\le(1+r)/4$. In particular measuring and storing
only a classical result gives at most .5. A qubit with classical
flags gives at most .75. The argument permits input-dependent
success since the sum includes each input's own acceptance.

Interval evaluation gives $.98821<F<.98823$. Erasing the
off-diagonal terms in the sending basis gives
$.49980<F<.49982$. The bound assumes no preparation label,
shared entangled resource or second channel reaches the decoder.
The calibrated words must probe a common arrival, with no earlier
knowledge of the later detector choice. A classical simulation
given the input ray can plainly calculate this table.

This establishes a three-level transport capacity on the stated
interface. The trace rule and detector are supplied. The result
does not identify a particle species, exchange statistics, free
dispersion or a physical colour measurement.
