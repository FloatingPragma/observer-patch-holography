# Which clock times the phase?

22 December 2026 · 2a · Finite check on Duet L0

[Executable](witness.py) · [Receipt](witness.json). Run
`python -m model.candidate_laws.duet.openwave.free_age.witness` from the repository root.
The program evaluates specified positive-probability branches with the
[native law](../../candidate.py).
It uses no data from a trajectory reader. These are support statements,
not estimates from a selected archive.

## Two turn sequences and two clocks

Start a double at 0 in $e_0$, a vacancy at 1 and singles elsewhere,
all other hands $e_4$. Start with blank links, doubled price 7 at
0, 4, 6 and 6 elsewhere. Compare two approved 0–4 load offers with
choices 1,1 (holds) or 0,1 (out to 4 and back). Keep all-ready
branches. In the latter arm fix work 3 and tag 4 at the two singles left
behind. These answers have positive probability. The double factors from
each left-behind detector and retains its three lower levels. Both arms
return all prices and seam labels.

Insert $n-1$ all-ready stable questions of face 0, payee 0, between the
turns. Face 0 touches 0, 4 and 1. The traveller counts $n$ ticks after
the first port through the second. As a control put the same questions
before both turns. The recorded totals at 0, 4 and 1 through final
cancellation agree in either ordering, $(n+2,n+1,n)$. Take one of two
next offers on fresh branches.

* A successful strict 0–1 comparison with choice 0, retaining work 3,
  tag 4 at 0. At 1 sum over all work readings and count tags 0 or 3
  as ground. The strict sign and seam are scalar here. The final
  port 1 preserves the ground projection.
* A reserve offer 0→1. Read whether the half transfers. This uses
  two readiness answers without a final phase or work detector.

For $n=25$, replace face 0 by a face touching just one end of the trip
among 0 and 4. The table gives conditional ground-tag probabilities.
In the face 10 column the receiver 1 records only the terminal tick.

| Preparation | Face 0 between | Face 0 earlier | Face 10 at 4, away from 0 and 1 | Face 5 at 0 and 1, away from 4 |
|---|---:|---:|---:|---:|
| Holds | .682796 | .740944 | .740944 | .682796 |
| Trip | .729231 | .742646 | .729231 | .742646 |

The relevant clock follows the double. The reserve offer after the
trip succeeds with probability .79765289 after 24 intervening shared
marks and .79699428 after the same marks earlier. A beat introduced
only by the terminal detector cannot change that reading.

Reverse the initial double and vacancy while keeping the ground hand
at 0. Complement the two 0–4 choices. This reverses the signs of the
effective turns. On the shared face both readings for a positive trip
equal those for negative holds, and conversely, at every tested age.

## Identifiability

No choice of the two score-one axes is needed. The 0–4 port is 5. Its
triplet projector $P$ has ground expectation $p=2/5$, since the ground
direction is $N_1$ and $(1-(N_1\cdot N_5)^2)/2=2/5$ in the
[port frame](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py).
The two effective turns both have sign $+$ on holds and both $-$ on the
trip. Put $u=\exp(\pm i\pi/6)$,
$a=[1+p(u-1)]^2$, $b=p(1-p)(u-1)^2$, and $\delta=e^{-1/32}$.
Up to common amplitude the ready map is 1 on score one with phase
$e^{-i\omega}$ and $\delta$ on ground. As $P^2=P$ the ground component
after both turns is $a\delta^n+b e^{-in\omega}$ and the norm squared is
$N=|a|\delta^{2n}+1-|a|$. Denote normalized ground probability by $g$.

The strict tag score is $\delta^2g/[1-(1-\delta^2)g]$ because of the
last ready answer. The reserve success probability is
$e^{-2.5/16}e^{(\sqrt5-3)/32}[1-(1-\delta^2)g]$. Either inverts for $g$.

Subtract $|a|^2\delta^{2n}+|b|^2$ from $Ng$, then divide by $\delta^n$.
The two answers are the real parts of $2\overline a b e^{-in\omega}$
with conjugate coefficients $-.119655375505\mp .012861561237i$.
Their sum and difference recover cosine and sine. At $n=1$ this identifies
the signed phase advance modulo $2\pi$ relative to the calibrated port
orientation. Both readers check $\omega=1/16$ at ten ages through 101,
including a full turn. The raw probabilities contain amplitude filtering.
Only after calibrating that attenuation and the two port settings do the
quadratures have unit radius.

The receipt's `shared_log10` includes every specified opportunity, all
ready answers, fixed tags on the earlier transfers, fixed home-0
terminal answers and pooled ground outcome at 1. For the trip it is
−6.78 at age 1 and −66.77 at age 25. These sparse branches give a
finite identifiability argument. Estimation requires the ordinary
unrestricted histories. The initial port is stochastic in those
histories. A mass, calibrated rest-energy relation and frequency
rigidity for the entire free process remain open.

## Independent check on the unrestricted releases

[Native replay](replay.py) · [Receipt](replay.json) · [Source](release.py).
Run `python -m model.candidate_laws.duet.openwave.free_age.replay`.
This check takes 24 cases from the archived 6,144 trials for debugging,
without estimating a population frequency from the subset. For each
initial sign and each of travelling or stationary, use the first recorded
length up to 80, 81–300 and 301–600 proposals. These twelve cases all
happened to end in the ground group. Add the first six further histories
of each sign up to 300 proposals with at least four movements touching 0.
These rules use the settings and earlier motion only.

The native calculation replays every nonterminal comparison at its
observed answers and follows the original load deviation. At cancellation
withhold both endpoints' work and phase answers. Use the same accepted
setting and branch over the three possible work outcomes at 1, weighting
the full tag distribution by their probabilities. At 0 choose the most
probable work and phase answers. This conditioning is harmless because
the initial ground-sector sign and the upper-sector opposite hand stay
in different sectors. The strict gate is scalar there, and the swapped
pair remains a product. The predictions are for tag groups {0,3}, {1},
{2}, in that order. All three occur in the expanded set.

Independently propagate the three-level density matrix on each recorded
question, multiplying by the actual ready or wait amplitudes at the
quoted price. Compare the trace after common scalar normalization and
the log of each positive conditional tag probability with the
[trajectory reader](meter.py). Test all nine models, including
dephasing only across distinct scores. The variable-frequency polynomial
is checked at four other angles on both the entire carrier path and the
portion away from 0. All 1,272 numerical comparisons agree within
$10^{-8}$. This checks the implementation on the selected cases. It does
not increase the number of independent histories.

## Equal attempts, unequal phase

[Refusal check](refusal.py) · [Exact branches](refusal.json)

After the first mixing turn on 0–4, repeat the choice-1 offer
until the second turn. On each intervening question let the partner
wait. The holder sometimes waits and sometimes answers ready. These
are computable branches of the same law. Keep the prices and both
turns fixed. At two attempts the distinction is already visible.

| Attempts | Holder ready | Ground tag group at 1 after the trip | Next ready probability at 0 | Recovered cosine | Recovered sine |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | .742646 | .816250 | .998048 | .062459 |
| 2 | 1 | .780206 | .814367 | .998048 | .062459 |
| 2 | 2 | .737192 | .816524 | .992198 | .124675 |

The next ready probability at 0 is read after return and before any
terminal work or phase measurement. The ground tag probability sums
over the accepted receiver work answers, conditional on approval
and the fixed opposite answers.

The probabilities themselves also change because a wait attenuates
the two scores differently. For $n$ attempts and $k$ ready marks
replace $\delta^n$ in the ratio of ground to excited amplitude
by $\delta^k/w^{n-k}$, with $w$ the [wait multiplier](METHOD.md#likelihood-of-one-history)
at the holder's price. The two arms, trip and holds, then recover
both quadratures by the same inversion above. Either the readiness
or the terminal tag reading suffices for this calculation. Check
thirteen $(n,k)$ pairs, reversing the refused answers at fixed totals
where their order can change. The two rows with equal $n$ require
different phases, incompatible with a single phase rate per attempt
under the same filters and port actions.

The specified positive branches are rare. These numbers are finite
predictions, separate from the sampled [guided delay](README.md#varying-the-delay).
