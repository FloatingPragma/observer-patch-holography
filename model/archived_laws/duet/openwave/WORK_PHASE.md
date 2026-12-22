# One crossing, two readings of a deposited field

**At 9–18 the work of a passing sign predicts a phase on the single
travelling the other way.** Calibrate one unit on the positive field.
Reversing the deposit reverses the angle. A second traversal doubles
it. Both signs of the probe give the same angle when referred to
their own blank measurements.

[Native calculation](work_phase.py) · [Receipt](work_phase.json).
Run `python -m model.candidate_laws.duet.openwave.work_phase` from
reverse-engineering-reality. The probabilities are calculated on
specified records, some as rare as \(10^{-49}\) per opening. No
sample of those records is claimed.

## 1 · Preparation and matched records

Start with the [dipole comparison](DIPOLE.md) at reserve 19, blank
seams and upper hand \(e_4\) everywhere. Prepare load deviations
\(s,-s,t\) at 0, 13 and 12 respectively, each of magnitude one.
Keep a source route ending in cancellation at 13.

| Crossings of 9–18 | Source route |
|---:|---|
| 0 | 0–4–3–8–18–13 |
| 1 | 0–1–2–9–18–13 |
| 2 | 0–1–2–9–18–8–3–2–9–18–13 |

The extra circuit tests a second deposit on the same preparation.
Keep successful moving settings with work answer 3 and phase 4
at each new single, except for **phase 0 at 18 on cancellation**.
That native projection prepares \((e_0+e_3)/\sqrt2\) on the single
at 18, with reserve 19.5. The original phase-4 selection is a control.

Match a setting-0 load question at 12–13 with both waiting. Follow
probe \(t\) along 12–11–10–14–19–9 using the same work-3 and phase-4
selection. Before crossing 9→18, keep \(k\) setting-0 load questions
with 9 waiting and 18 ready. Each adds one tick at 18 without turning
either hand. Keep the moving setting with both ready and **all** final
work and phase answers. Each listed contact shares a home with the
next. Match each participant's questions from opening through its
last listed contact. Unrelated events avoiding every pending home
are summed out as in the dipole calculation.

## 2a · What 9 and 18 measure

The probe's move costs \(W_t\), the combined debit to the two
reserves. The [odd transfer](FIELD.md) gives \(W_t=1-2te\), so
use \(e=(1-W_t)/(2t)\) without consulting the seam register. The
upper probe hand also gives \(W_t=2\log(p_{18}/p_9)/\beta\) using
its next ready probability after arrival and its incoming probability
before selecting success. Both denominators include waits. This
checks every payment to \(10^{-11}\) in calibrated work units.

Observer 9 receives the single. Write \(C_k=P(0)-P(3)\) for its
phase contrast, summing the noisy work replies. At \(t=+1\) the
receiver predicts the following conditional readings.

| Field from work | Payment | \(C_0\) | \(C_1\) | Angle against blank |
|---:|---:|---:|---:|---:|
| 0 | 1 | −.548138 | −.611892 | 0 |
| +1 | −1 | −.397143 | −.485705 | +.277778 |
| −1 | 3 | −.657110 | −.691168 | −.277778 |
| +2 | −3 | −.215700 | −.322282 | +.555556 |
| −2 | 5 | −.715704 | −.717455 | −.555556 |

### Independent phase calibration

Let \(b=\log(p_D/p_0)=.1636271243\) from [neutral singles](PAIR_ENERGY.md)
at equal price. Each ready reply changes the ratio of doublet to
ground probabilities by \(e^b\), independent of reserve. Through the
final exchange there are \(k+1\) such replies on the prepared single.
Its normalized interference amplitude is therefore reduced by
\(1/\cosh((k+1)b/2)\). The turn preserves the two blocks. The noisy
work filters rescale their cross term by a common factor. The sharp
0-minus-3 observable reads only that term.

Set \(X_k=C_k\cosh((k+1)b/2)\). For a fixed phase step \(\delta\),
\(X_k=\Re[Z\exp(-ik\delta)]\). Obtain the step from the **blank**
positive probe with one additional reading \(C_2=-.653871\),

\[
\delta=\arccos\frac{X_0+X_2}{2X_1}=.1636271243,\qquad
Z=X_0+i\,\frac{X_1-X_0\cos\delta}{\sin\delta}.
\]

The positive step fixes a phase convention. Conjugating every
quadrature would reverse every inferred angle. The blank removes
the fixed turn and analyser phase for each \(t\). Calibrate
\(u=Z_{+,1}/Z_{+,0}\) once. Predict \(Z_{t,e}=Z_{t,0}u^e\) and
both raw contrasts for the other seven nonzero cases. All agree
within \(10^{-11}\).

## 2b · What the agreement identifies

For a single moving 18→9, [Duet](../candidate.py) applies the adjoint
link. Its triplet and doublet phases are \(-e/9\) and \(+e/6\).
Their difference predicts \(\arg u=5/18\). This coefficient is a
law input. The work comparison and the held detector records check
the prediction on the same exchanges.

* At identical payment 3, choosing preparation tag 3 at 18 reverses
  both contrasts. Tag 4 gives zero for both.
* Pooling final phase answers 0 and 3 preserves every conditional
  probability of the remaining phase and work labels across deposits
  at fixed \(t,k\), to \(10^{-12}\). The earlier payments remain
  distinguishable. See [the coarse detector](BACKREACTION.md).

The [common shift](CURRENT.md) of all link coefficients cancels.
The [surviving probe](CARRIED_CURRENT.md) cannot itself reveal this
relative link phase while travelling alone. Its work and the opposite
single's response agree on a signed contact record. Absolute charge,
a calibrated spatial force and a common physical normalization for
those readings remain open.
