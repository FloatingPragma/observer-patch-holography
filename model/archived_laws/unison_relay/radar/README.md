# Can the sender tell who answered?

**Home 1 identified the responder in 144 of 192 trials** when it
knew the opportunity to reply. With that write hidden too, it got
both answers right in **94 of 192**. The sender used its own noisy
record. Separate paired runs show how changing a remote choice
changes the reading back at the sender.

[Plan](PLAN.md) · [Acquisition](runs.py) · [Delivered records](returns.npz)
· [Seals](receipts.json) · [Reader](read.py) · [Scores](read.json)
· [Input audit](test_radar.py)

## 1 · What ran

All 327 preparations ran [Relay](../law.py) to settlement on the
complete 20-home sphere at level 0. The pinned Collider executed each
write. The opposite legal service order reproduced each history.
All 20 homes agreed on each active record, giving 327 distinct histories,
14,190 active writes and 6,540 seals. Each home uses the reference
period $\pi/(6\ln 3)$ per active write.

On write 1 the 1–2 contact carries a signed unit pulse or zero.
A responder holds a double until write $g$, then chooses between
two exits A and B by its own contact order. The apparatus sets the
initial loads, ballots, full turns and which offers allow motion.
It sets the responder's preceding outward closing errors to zero on
A and +0.001 on B. Both possible destinations hold the arriving load.
All holds end after write 36. The experiment measures a response
under these settings. Its frequency under random openings is unknown.

## 2a · When does the choice come back?

The 135 controls share meter draws across settings. Vary $g$ from 2
to 6. A positive pulse first changes the choice from B to A when
$g=2+d$. A negative or absent pulse selects B throughout. To isolate
the return, force A or B with the pulse held fixed. The difference
at the original contact first exceeds $10^{-8}$ on write $g+d$.
The table shows the positive pulse with $g=5$.

| Responder | Lag $d$ each way | First choice sensitive to sign | Return at 1 | Closing shift A minus B |
|---|---:|---:|---:|---:|
| 4 | 1 | 3 | 6 | −0.262869 |
| 14 | 2 | 4 | 7 | −0.035261 |
| 11 | 3 | 5 | 8 | −0.014136 |

Moving the opportunity to 6 delays each return by one write. The
responder uses the preceding close, so the first sensitive reading
there is on $1+d$. With equal stationary periods, subtracting the
wait $g-(1+d)$ from the sender's elapsed $g+d-1$ gives $2d$ periods.
The [angular response](../exchange/DEPTH.md) predicts the paired local
differences within $5\times10^{-14}$. Shared errors cancel in this
comparison. A sender in one trial lacks the other history.

## 2b · What can one sender infer?

In 192 independent trials the responder is uniform among the three
homes. Independent fair bits choose the sign and $g=5$ or $6$.
Home 1 reads the sign from its first contact. It compares predicted
waveforms with its imaginary loop traces and outward closes on
writes 2–36 and the next opening averages on 3–37. Each channel
has Gaussian error of variance 3. The score is minus the sum of
squared residuals divided by six.

The one-sided binomial tails are $4.29\times10^{-32}$ against
one in three and $5.41\times10^{-25}$ against one in six on the
same trials. After revealing both settings, the summed log likelihood
advantages are 168.30 over a silent responder, 639.82 over the other
exit, 161.75 over an opportunity one write early and 191.34 over one
write late. Each exceeds the planned $\ln 100$ threshold.

The sender recognizes an entire waveform. A single noisy trace need
not locate the first shift. Relating the lag to range requires a
launch time, a speed and a comparison of clocks. Observers can match
contact words by origin write after delivery. Receipt time supplies
no travel time.

* [Signal speed](SUPPORT.md) compares the measured lags with the
  speed inferred from two angular bands.
* [Optical geometry](OPTICAL.md) tests possible 3D interiors against
  the angular lags and the clock imports of homes 1 and 5.
* [Returning loads](RETRACE.md) tracks a separate round trip.
  Changing one detector draw accounts for an apparent extra write.
  A gravitational delay and a stable particle remain open.

## Replay

From the repository root with the adjacent Collider checkout, the
first two commands after setting the module path rerun the settlements
for the sender and the [detector control](MATCHED_PLAN.md).

~~~sh
base=model.candidate_laws.unison_relay.radar
python -B -m "$base.runs" ../large-defect-collider
python -B -m "$base.matched_runs" ../large-defect-collider
for task in read support optical retrace matched
do
    python -B -m "$base.$task"
done
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/radar
cd Lean
lake env lean ../model/candidate_laws/unison_relay/radar/Cap.lean
~~~
