# When the axes return, does the phase return too?

**Observer 1 sees nearly opposite interference after the two orders
of 20 holds. After 40 holds the phases agree within .00018 radians.**
The two final polarization frames differ by less than .003 radians
in both comparisons. The effect survives every readiness history
in the sense of a sum over all trials. A [moving sign](RETRACES.md)
gives a second test.

These are finite predictions of [Duet](../../SPEC.md) under supplied
offers. The angles describe internal polarization. The test supplies
no physical rotation, electron identity or angular momentum standard.

[Calculation](interference.py) · [Orientation tables](../frames/AXES.md)
· [Axial control](../ROTATION.md) · [Exact obstruction](../TURN_WORDS.md)

## 2a · Two readings at the same detector

Use the [L0 prices and loads](../CURRENT.md) with a vacancy at 0
and a double at 2. Homes 0, 1, 2, 4 and 6 have reserve 3.5, others 3.
All edges are blank. Supply $e_3$ away from 0. At 0 prepare
$(e_0+i^k u)/\sqrt2$ for $k=0,1$ on independent copies.
Here $u$ is the normalized projection of $e_3$ on the nontrivial
doublet eigenline of port 1, with positive real $e_3$ component.
The preparation and detector frame are supplied.

A digit 0, 1 or 5 calls for a load hold at 0 with 6, 1 or 4
respectively, always setting 0. Read strings in time order.

* A is **01511551551555**. It was selected for reversing the
  axial polarization with survival amplitude below .001. One can
  enumerate pairs of seven-letter strings, comparing the first
  image of the axis to the inverse image of the opposite axis under
  the last seven. No terminal interference answer enters this choice.
* B is **111111**, an axial half-turn.
* Compare AB with BA, then ABAB with BABA. Repeat each designated
  offer through joint readiness. Next bring the double from 2 to
  1 at setting 1 and cancel 0–1 at setting 0, again repeating each
  through approval. No unrelated offers enter this protocol.

A ready reply adds one tick for its home even if the other waits.
Home 0 counts 20 or 40 approved holds plus any extra ready replies
before the last contact. Home 1 reads its cancellation tag on that
shared event. The clock counts can differ between trials. The
supplied opportunity sequence replaces the proposal lottery.
There is no selection on refusals, work readings or phase tags.

Let $\Delta_k=P_k(0)-P_k(3)$ for the two final phase answers at 1.
Record $Z=\Delta_1+i\Delta_0$. All other tags score zero.

| Repetitions | $Z$ starting with A | $Z$ starting with B | Phase difference |
|---:|---:|---:|---:|
| 1 | .188992 + .078819i | −.189052 − .079098i | $\pi$ within .001146 |
| 2 | .145433 − .039897i | .145374 − .039909i | 0 within .000179 |

An incoherent mixture of the same two inputs gives zero for both
quadratures. Replacing all holds by axial holds gives the same
nonzero reading for both orders. For example at length 20 it is
−.128740 − .248866i. These are calculated probabilities, rounded
here. For scale, with 20,000 independent trials per real component,
the chance that any of eight component estimates errs by more
than .028 is at most $16\exp(-20000\times.028^2/2)<.01$ since
the scores are in $[-1,1]$. This could resolve the reversal.
The small residual angles are numerical predictions.

## 1 · Predict the sign from polarization alone

Use the [measured three-dimensional matrices](../frames/forecast.py)
for holds on a vacancy. The different funding and the other homes
in that calibration do not change these matrices. Within the upper
doublet D all readiness filters are scalar. Write $a,b$ for the
polarization rotations of A and B. For $P=(I+b)/2$ the projector
onto the axis of the half-turn, the probability of remaining on
that axis after A is

$$
\epsilon=(1+\operatorname{tr}(Pa))/2=4.8610\,10^{-7}.
$$

In the eigenbasis of B, its action on D is proportional to
$\operatorname{diag}(-1,1)$. For the unitary of A the squared
modulus of each diagonal entry is $\epsilon$. Thus the two
orders agree on the small diagonal part and have opposite
off-diagonal parts. Their relative unitary has determinant one
and half-trace $h_1=2\epsilon-1$. For two repetitions put
$w=(1+\operatorname{tr}(ab))/4$. Removing the same determinant
phase from both orders gives two determinant-one matrices of
common half-trace $c$ with $c^2=w$. By Cayley–Hamilton the
difference of their squares is $2c$ times their difference. The
second relative half-trace is therefore $h_2=1-8w(1-\epsilon)$.
All arbitrary common phases of A and B cancel.

| Repetitions | Relative half-trace on D | Polarization mismatch $2\arccos \lvert h\rvert$ in radians |
|---:|---:|---:|
| 1 | −.99999903 | .002789 |
| 2 | +.99999992 | .000798 |

In particular the sign is predicted without choosing the sign of
either primitive spinor. A polar reading of the final orientation
alone loses it. A closed path made by joining the nearby frames
along the shortest rotation is an interpretation of the data.
No such joining operation was applied.

## Why a separate reference survives this test

On a hold the peer stays upper and has ready probability $q$.
If the five ready amplitudes are $r_i$ and wait amplitudes $s_i$,
the matrix element $ij$ is multiplied before the turn by

$$
 \frac{q r_i\overline{r_j}}
 {1-s_i\overline{s_j}-(1-q)r_i\overline{r_j}}.
$$

This sums the rejected attempts. The denominator is nonzero since
joint readiness is uniformly positive. On a triplet–doublet cross
term the factor depends only on the triplet index. Thus the cross
term evolves by a triplet matrix on one side and the measured D
turn on the other. The incoming double is upper and the strict
sign reverses the same upper component in both arms. The common
terminal turn is axial. The noisy work reading attenuates the
contrast by $(2\sqrt{22}+2)/15$ on summing all three outputs.

Both the input reference and measured reference row select $e_0$.
They are right and left eigenvectors of the triplet action of B
with the same eigenvalue. Moving the outer B from the end to the
beginning therefore preserves this matrix element for both orders
and both repetition counts. The rest of the triplet can change.
For $D_w$ the D product in time order and $L$ the D turn on the
final strict comparison, one complete reading predicts the other,

$$
 Z_{(BA)^n}=Z_{(AB)^n}
 \frac{\langle e_3|L D_{(BA)^n}u\rangle}
      {\langle e_3|L D_{(AB)^n}u\rangle}.
$$

The checker independently traces out the peer in the
[native branch operators](../../quantum/instrument.py), including
all 225 approved terminal branches. Truncating at 24 attempts per
hold or terminal question omits probability at most
$41(1/4)^{24}$ in the longer test. The intervening approach succeeds
almost surely with an upper double and never touches 0. Numerical
comparisons use absolute tolerance $2\,10^{-11}$.

## 2b · What a spatial interpretation would require

The same readings fit a local internal rotation at a fixed address.
The [bearing comparison](../frames/CHART.md) does not identify
these axes with spatial directions. For OW-06 and OW-07 one must
establish a physical rotation or exchange on the identified
excitation. The residual frame angles matter. In particular this
test does not contradict the [finite word proof](../TURN_WORDS.md)
or the **positive** sign of twelve turns about a single port.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.interference
~~~
