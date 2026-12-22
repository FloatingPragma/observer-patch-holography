# Does a transfer reach a separate electric detector?

**On the pooled L2 records, yes.** The interaction also predicts
the strength from a second part of the loop report. The outside
electric comparison is inconclusive on each individual sphere
and on the pooled L3 records.

[Plan](PLAN.md) · [Reader](impulse.py) · [All scores](impulse.json)
· [Independent checks](test_impulse.py) · [Replay](README.md#replay)

## 1 · Use a fair assignment without selecting the future path

Start at active label $t\ge2$. Keep an odd total at the last
appointment of both homes. Let $s=+1$ if the lower address
gets the larger outgoing load and $-1$ otherwise. Their
opening difference has zero mean and a fair sign because
the common electric reading cancels. The sign has no other
effect on the link equation during this write. The first
write would also use it to prepare a link, so it is excluded.

The two assignments leave the same numbers of vacancies
and doubles at the end of that active write. Therefore
[consent](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/sphere.py) admits the next active
label for both or for neither. Require that label alone.
Any later route or stop can differ.

A launch edge belongs to two corner rings. Select in edge
order, excluding shared corners and direct edges between
the corners of different launches. The selection uses
incoming loads, slots and adjacency. Condition on the past
and the other decisions at this write. The retained signs
are independent and neither selection nor admission of the
next write reveals them. The rings have no other selected
launch and the electric listeners are disjoint.

## 2a · Three meters

Let $C_{ej}=\pm1$ denote the traversal direction of launch
edge $e$ in ring $j$. Its lower-address load gain is a fixed
number plus $s/2$. The gain generates opposite phases in the
two blocks and commutes with the [link motion](../../unison_loom/connection.py).
On taking the trace around the ring, the next loop means obey

$$
 a_s=a_* e^{is C_{ej}/18},\qquad b_s=b_* e^{-is C_{ej}/12}.
$$

The starred quantities are unknown centres of this conditional
comparison. The detector needs neither one. For the two complex
reports $A,B$ use the signed imaginary response $s C_{ej}Z$,
where $Z=(2\Im A-3\Im B)/5$. Its expectation over the launch
and detector errors is

$$
 \beta=\tfrac25\sin(1/18)\Re a_*+
        \tfrac35\sin(1/12)\Re b_*.
$$

A second estimate uses only real readings,
$\widehat\beta=\tfrac25\tan(1/18)\Re A+
\tfrac35\tan(1/12)\Re B$. Both estimates average the two
rings. They use different instrument errors at the same
assignment. At identity centres $\beta=0.16651668\ldots$.
For infinitesimal changes the corresponding derivative is
the [central stiffness](SECTOR.md). Here the signal is finite.

For an independent electric measurement take another edge $f$
of that ring. Let $O$ be the mean of the two openings, $D$ the
closing and $J$ the signed gain there. Form

$$
 U_f=3[(D_{f,t}+O_{f,t+1})/2+J_{f,t+1}-D_{f,t+1}] .
$$

The [electric balance](../../unison_loom/BALANCE.md) gives
mean $\sum_j C_{fj}(6/m_j)Z_j$ with $m_j$ the size of a ring
and $Z_j$ its noiseless imaginary combination. The next actual
transfer has been subtracted, regardless of its route. For
each launch ring average $s C_{ej} C_{fj}(m_j/6)U_f$ over
the other edges. Only the contribution of that ring changes
with the launch. Its signed expectation is again $\beta$.
Average the two rings. Repeat using only edges incident on
neither launching home. These **outside** listeners see no
direct launch current. For controls read the loop before the
update or substitute $D_{f,t}-O_{f,t+1}$ at the outside edges.

## Scores

| Panel | Launches | Real forecast | Imaginary response | Electric | Outside electric |
|---|---:|---:|---:|---:|---:|
| L2 all | 46,909 | 0.0795 | 0.0809 ± 0.0048 | 0.0874 ± 0.0096 | 0.0831 ± 0.0124 |
| L3 all | 8,098 | 0.0685 | 0.0874 ± 0.0112 | 0.0710 ± 0.0231 | 0.0765 ± 0.0295 |
| L2 labels 3–8 | 8,238 | 0.0975 | 0.0899 ± 0.0119 | 0.0826 ± 0.0236 | 0.0837 ± 0.0305 |
| L2 labels 65 onward | 10,323 | 0.0641 | 0.0713 ± 0.0097 | 0.0534 ± 0.0200 | 0.0548 ± 0.0257 |

Errors here are descriptive scatter divided by the square
root of the number of launches. The tests instead exploit
conditional sign symmetry. For a residual $y$ sum
$\lambda y-\log\cosh(\lambda y)$, then average the
**exponentiated** scores with equal weights at 0.004, 0.012,
0.036, 0.108 and 0.324 and take the log. A symmetric residual
has mean factor one. For absence use the signed reading, for
the unit response use identity strength minus the reading.
Take both signs of the difference from $\widehat\beta$ as
separate checks. These tests concern additive signed responses
with symmetric errors. A zero unconditional mean alone would
not suffice.

Under the rotation law, after subtracting the symmetric
response each signed measurement contains a fixed offset times
$s$ plus symmetric noise. The real forecast has the same form
after centring. At the electric listener the preceding closing
noise can be held fixed as part of the past. The next current
must be removed before using this argument. The corrected
earlier scores depend on the next opening averages and detector
errors, which are independent of the next allocation contrasts.
Thus factors can be multiplied up to consent without conditioning
on a preselected duration. This reasoning uses the calibrated
continuous noise law, with floating arithmetic checked separately.

| Panel | Over no loop response | Over unit loop response | Over no electric response | Over no outside response | Over unit outside response |
|---|---:|---:|---:|---:|---:|
| L2 all | 115.66 | 139.69 | 32.94 | 20.95 | 21.08 |
| L3 all | 26.75 | 19.58 | 2.86 | 1.95 | 3.14 |

The exploratory threshold is 14.06. On the two pools the
earlier loop and outside blank do not pass. Neither does
a discrepancy from the real forecast. The separate triplet
and doublet imaginary scores against absence are 90.53 and
70.31 at L2, 14.75 and 14.12 at L3. The highest single-history
score for the combined loop is 11.58, for the outside electric
3.79. The response is weak relative to individual meter noise.

## 2b · Reach of the result

Homes 0 and 319 or 0 and 1279 compare measured reports one
active label apart, with reference increment $\pi/(6\log 3)$.
This tests an impulse response at one lag. It supplies no
independent ranging calibration, angular speed or gravitational
source. The [clock comparison](HANDS.md) tests one additional
use of the same measurements.
