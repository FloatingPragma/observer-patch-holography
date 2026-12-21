# Read the traveller's phase after a closed circuit

**Observer 6 can tell whether a distant face repaired a source's
trail.** The probe goes from 0 around a pentagon and back to 0. Its
last move leaves the same price in both cases. When it meets its
opposite on 0–6, the phase contrast at 6 differs. Changing the source
sign or reversing the trip reverses the inferred angle.

[Calculation](loop.py) · [Probabilities](loop.json) ·
[Calibration with a different detector](RETURN_CALIBRATION.md).
From the repository root run

~~~sh
python -m model.candidate_laws.duet.openwave.loop
~~~

These are finite predictions on rare records. The complete matches
below have probabilities from about $8\times10^{-26}$ to
$3.2\times10^{-23}$ per opening. No sample precision is claimed.

## 1 · Preparation and matching

Use L0 with blank edges and reserve 6.5 everywhere. A sign means
the load minus one. Put a source $s$ at 9, a probe $t$ at 0 and
its opposite $-t$ at 6. Both signs range independently over $+1,-1$.
All other loads are single. Start the hand at 0 in one of two
supplied rays $(e_0+u e_3)/\sqrt2$, with $u=1,i$. All other hands
start at $e_4$. Use the free proposal lottery throughout.

Follow the source to 8 and match a face comparison at 2,3,8,9,18
with payee 18. Compare three preparations.

| Case | Source path | Face answers | Result at 2–3 |
|---|---|---|---|
| Written | 9–2–3–8 | Only 18 waits | Signed reading $-s$ |
| Erased | 9–2–3–8 | All ready | One unit released to 18, reading zero |
| Short | 9–18–8 | All ready | Stable, reading zero |

The face update in the middle row changes no load. The first two
rows match prices, tick counts and incoming hands at 2 and 3.
The short path gives a separate zero reference.

1. Follow the probe along 0–1–2–3–4–0 or its reverse. Its first
   step can occur anywhere relative to the source comparisons. Its
   second step follows the face event. Use moving settings and both
   ready answers on every source and probe move. Retain work 3 and
   phase 4 on each new single. Those are readings on the opposite
   hand. The probe has no sharp detector on these moves.
2. Immediately after traversing the middle edge $a\to b$ on 2–3,
   take two ready reserve transfers there. For a crossing debit of
   3, 1 or −1 the two donors are respectively $(a,a)$, $(a,b)$ or
   $(b,b)$. These matched histories restore the probe price to 5.
   Each gives it two more ready answers. No extra turn occurs.
3. At the end of the circuit 0 has recorded two ticks. The probe has
   reserve 4 and its opposite at 6 has 6.5. Take their next common
   comparison, a load question with choice 0 and both ready. This
   cancels the pair. Home 6 reads the probe at its first tick and
   home 0 records its third. Sum all work replies and both phase
   replies except the one tested.

Each participating home matches its questions through its own last
listed action. The other proposals are summed by dividing the next
required setting weight by the probability of touching any home
with questions left. There are five allowed orders for each long
path and four for the short path. The reported match probability
includes the final ready answers. Other matches contribute zero to
the rate per opening. The reported ticks refer only to these local
prefixes. No simultaneous distant positions are needed.

## 2a · Predict the last answer from work

Let $d=+1$ on the listed circuit, $-1$ in reverse. Write $W_i$ for
the debit summed over both reserves on probe move $i$, excluding the
two balancing transfers. The [odd transfer rule](FIELD.md) gives

$$
 W_i=1-2t\,d_i e_i,\qquad
 C=\frac{\sum_i W_i-5}{2t}=-\sum_i d_i e_i,
$$

where $d_i$ is the direction relative to increasing addresses, and
$e_i$ is the signed reading just before the move. All five edges are
distinct. Only 2–3 can contribute, giving $C=sd$ on the written
route and zero in the controls. Thus the experiment uses the recorded
payments to predict a signed circuit sum.

The moving hand gains phase $-d_i e_i\theta$ on the doublet relative
to the triplet. Each factor commutes with the turns and filters.
Changing the reserve multiplies a ready filter by a scalar. The
balancing transfers and all prior detections on the other hands can
change the match rate. The normalized response on the probe changes
only by the accumulated phase when the same circuit, probe sign
and input are compared. The strict partner lies in the doublet, so
the strict sign contributes the same fixed relative minus in all cases.

At 6 take $X_u=P(0)-P(3)$ given the match. The phase projector
difference reads the cross term between the two blocks. The two
inputs therefore give $Z=X_1-iX_i$. Before inspecting the written
response, use the [.277778-radian unit](RETURN_CALIBRATION.md)
from the returning single to predict the traveller's reading

$$Z_{\rm test}=Z_{\rm short}\exp(i C\theta).$$

| Source | Probe | Direction | Middle debit | $X_1$ short | $X_1$ written | Angle relative to short |
|---:|---:|---:|---:|---:|---:|---:|
| + | + | + | 3 | −.193922 | −.075705 | +.277778 |
| + | + | − | −1 | −.139538 | −.218750 | −.277778 |
| − | + | + | −1 | −.193922 | −.297272 | −.277778 |
| − | − | + | 3 | +.486748 | +.430927 | −.277778 |

Both quadratures agree within $10^{-12}$ in all eight combinations.
Erasing the written trail restores the short reading. Reversing both
signs preserves the complete matched history of scalar reserve changes
and reverses the angle relative to each probe's own reference. A phase
determined solely by that scalar history would agree under this test.

## 2b · What the return establishes

At fixed input, probe sign and direction the endpoint questions,
settings, local payments and earlier answers at 0 and 6 agree. Their
shared ancestral records differ. A model using only the direct
endpoint records fails. A phase rule using the signed interior
history is still possible. A constant phase convention at each
home contributes a telescoping difference, zero on this circuit.

Deleting just the accumulated phase on the probe restores the short
reading. Removing coherence between its two blocks makes both
contrasts vanish. Combining phase tags 0 and 3 at 6 hides both
changes even when retaining all other terminal labels.
The [single-sign bound](CARRIED_CURRENT.md) concerns measurements
before the destructive readout. Here the same excitation is followed
to cancellation, where the receiving single finally exposes that
coherence. The [four-tick comparison](CENTRAL.md) checks the whole
hand response.

This is interference within the transported hand. The recorded routes
remain distinct alternatives. The result supplies neither a spin
splitting nor a physical magnetic moment. Absolute electric charge,
calibrated distances and a transverse propagating field remain open.
