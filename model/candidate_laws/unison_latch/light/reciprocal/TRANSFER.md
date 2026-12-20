# Recovering a load history from the offers and closes

**Observer 8 can infer all 480 opening loads on six ordinary settled
spheres.** Two to four active writes suffice per history. The later
visits, load words and closes agree with the resulting conditional
predictions on all 6,480 later contacts. This gives a second way to
read a conserved current and to [test it as a gravity source](REGIONS.md).

[Code](current.py) · [Transfer comparisons](current.json) ·
[Opening bounds](load_bounds.py) · [Continuation](transport.py) ·
[Held readings](transport.json) · [Local proof](Balance.lean)

## 1 and 2a · Which data reach the observer?

Use [Unison Latch](../../law.py) on L1, 80 homes and 120 seams.
[Six ordinary openings](fresh.json.gz) run from 202612925 through
202612930. The [two preparations](seats.json.gz) and the
[fixed histogram](reservoir.json.gz) use controlled variants of
202612929. The panels overlap in eight controls, including the ordinary
case. There are 53 distinct inputs. The loaders verify the archive
digests and the deliveries of the completed histories. The
[transfer report](current.json) gives the three receipt hashes.

After settlement 8 can read the agreed journal from all homes.
Use appointment order within each active write and the sequence of
these writes. No prior access to a distant offer during repair is
assumed. A write advances the declared hand by a free interval
$\pi/(6\ln 3)$. Its [relation to proper time](RETURN.md) is separate.
This is a retrospective test on existing deliveries. The decoder
uses neither a new simulation nor a shortened repair.

## One comparison identifies the gain almost surely

Fix a seam and orient its gain $f$ towards the lower address. Read the
two offers $l,h$. With incoming central component $m$ put
$x=(l+h)/2-m$, $d=(l-h)/2$, $r^2=x^2+d^2$. The [ray rule](../../../unison_clasp/law.py#L26)
and the [loop update](../../law.py#L124) predict three possible closes,

$$
 C_f=m-G/3+f+(x/r)R_f,\qquad
 R_f=\sqrt{r^2+1+2|m|-2mf-f^2},\quad f\in\{-1,0,1\}.
$$

Here $G$ is the imaginary triplet trace of the loop gradient.
Initially $m=0$. The first offers set the port turn by
$d\sqrt{(1+1/r^2)/3}$. In subsequent writes propagate the inferred
link and electric matrices with the [Loom reader](../../../unison_loom/reader.py).
Only the level, faces and initial partners enter the layout.
The matrices are calculations from readings with the port and drive
calibrations supplied.

For two different gains the difference of closes is
$f-g+(x/r)(R_f-R_g)$. The gradient cancels even on the opening
where it depends on fresh offers. Given the past and $r>0$,
the angle of the fresh Gaussian pair has a continuous distribution.
Equality fixes at most two angles, or is impossible. Induction and a
countable union give exact recovery almost surely under the ideal
draws. This argument covers the actual gain even when its choice
depends on the signs. In real arithmetic exceptional ties can occur.
For $m=2,r=1,x=1/(\sqrt6-1)$ the alternatives 0 and 1 coincide.
The numerical reader accepts exactly one fit within $10^{-7}$.

| Panel | Contacts | Nonzero gains | Largest error | Nearest competing close |
| --- | ---: | ---: | ---: | ---: |
| Ordinary | 8,880 | 1,019 | 8.28 × 10⁻¹³ | 5.45 × 10⁻⁵ |
| Two preparations | 11,520 | 1,336 | 1.03 × 10⁻¹³ | 1.38 × 10⁻³ |
| Fixed histogram | 31,320 | 3,699 | 2.01 × 10⁻¹³ | 8.68 × 10⁻⁴ |

Reveal the reciprocal load words for scoring. Every gain agrees.
A zero-gain reader misses every nonzero transfer. Each alternative
uses the same recovered past. These margins do not bound propagation
of external measurement errors. The closes encode the gain through
the declared update, so the agreement tests invertibility. It gives
no independent calibration of work.

## How little of the journal suffices?

Let $a_i$ denote an unknown opening load and $b_i$ the accumulated
gain through the current contact. Require $0\le a_i+b_i\le2$. After
an appointment the two outgoing loads differ by zero or by the sign
of the offer difference. Their conserved sum fixes which by parity.
This gives integer inequalities $a_i\le a_j+c$. Propagate upper and
lower bounds until stable. Both resulting vectors satisfy every
inequality simultaneously and bound every feasible opening. This
relaxation takes the visits as given and leaves priority and stopping
out. Equality of the two bounds suffices for uniqueness.

| Opening | Number fixed after each successive write |
| --- | --- |
| 202612925 | 14, 79, 80 |
| 202612926 | 21, 70, 78, 80 |
| 202612927 | 32, 75, 80 |
| 202612928 | 26, 80 |
| 202612929 | 25, 77, 78, 80 |
| 202612930 | 34, 77, 77, 80 |

An initial check with word-derived gains suggested the four-write
bound. For the reported inference the decoder uses only the field
prefix and its visits. It stops at equality. This is a holdout by
input channel on known histories. It is not a prospective sample.

From the inferred opening and the public ballot order give the
[continuation](transport.py) each write's offers and the previous
hand signs. It calculates the priorities, visits, splits, closes
and expected loop signals through the delivered length. Withhold
all later visits, words, closes and all measured loops. On 54 later
writes every visit and word agrees. The largest absolute close
error over all writes is $8.37\times10^{-13}$. The predicted loads
pass the stopping test at the recorded end. For the 9,072 later
loop channels the sum of squared residuals in instrument units is
9,090.60. At corner 12 near 8, 204 of 216 land in their nominal
95 percent intervals. These checks require the actual offers.
They do not forecast the independent draws.

## What is conserved?

For incoming loads $a,b$ and local gain $f$ let $t=1$ for a strict
split of a vacancy and double and zero otherwise. Set $e(a)=(a-1)^2$.
The [finite proof](Balance.lean) verifies

$$
 e(a+f)-e(a)+t=J=(a+b-2)f,\qquad e(b-f)-e(b)+t=-J.
$$

Every home can retain the count of its strict encounters. Add it to
the present vacancy or double indicator to obtain $Q_i$. Summing
over any region cancels internal transfers, leaving only flux across
its boundary. This holds along the local appointments. In the six
ordinary histories 639 vacancies and 323 doubles move, while 57
strict splits leave 114 receipts. The initial 140 deviations become
26 live deviations and those 114 receipts. At 80 other contacts both
incoming loads are the same extreme. These contacts contribute
to the load score without any gain. Indeed for fixed incoming
loads and an independent fair orientation,

$$
 e(a)+e(b)=2\mathbb E[f^2\mid a,b]+2\mathbf1_{a=b\ne1}.
$$

Among single-load scores with a constant increment per strict
receipt and opposite local currents, symmetry under vacancy and
double exchange, zero on singles and a unit increment force $e,J$.
The proof also allows asymmetric scores and gives their two currents.

The [opening weights](../../law.py#L83) give a reason to try $Q$.
On independent loads with weights $1,5,1$ the negative log probability
is a constant plus $\ln5\sum e$. Thus for any normalized perturbation
from this distribution $p_*$,

$$
 H(p)-H(p_*)=\ln5\,\Delta\mathbb E\sum e-D(p\Vert p_*).
$$

If active service is required, fix a vacancy and double outside
the sample. The law on the remaining independent openings is unchanged.
The first derivative of the relative entropy vanishes at this reference.
This identifies a score in nats for the opening alphabet. A conditioned
regional record after service has a different distribution.
[The two-radius comparison](REGIONS.md) tests the proposed continuation.

## Reproduce

From the repository root run the following with the model environment.

    python -m model.candidate_laws.unison_latch.light.reciprocal.current
    python -m model.candidate_laws.unison_latch.light.reciprocal.transport
    python -m model.candidate_laws.unison_latch.light.reciprocal.regional
    python -m pytest -q model/candidate_laws/unison_latch/light/reciprocal/test_{current,load_bounds}.py

From the Lean directory run each file with the project toolchain.

    lake env lean ../model/candidate_laws/unison_latch/light/reciprocal/Balance.lean
    lake env lean ../model/candidate_laws/unison_latch/light/reciprocal/Nested.lean
