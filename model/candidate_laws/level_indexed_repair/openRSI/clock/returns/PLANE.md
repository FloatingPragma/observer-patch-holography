# If the plane covers all eight laboratories

**2a and 2b · Seed 1486.** Can making the other devices proper clocks rescue the pulse? There is a later comparison at 23 which is independent of the [two-relay calculation](README.md). For the orientation in the [laboratory][chart], a 40 driven by proper time must lose to 38 on both priorities, even with unequal link lengths. The reversed books have 40 first. The argument uses a transferred timing model and a particular direction of propagation. It leaves other assignments open.

## A comparison after the mark, by order alone

Use the same settings, tag, $K$ and $T$ as in the [return test](README.md). Start at receipt $K$ of 19. Take the first subsequent payment to 8, match it by occurrence and repeat with the first subsequent payment at each stop along
$$
19\longrightarrow8\longrightarrow21\longrightarrow38\longrightarrow23 .
$$
Count how many payments from 40 have reached 23 *before* that arrival from 38. Between priorities the count increases by exactly one while the selected 38 payment keeps the same ordinal. Thus this payment swaps order with one specific issue by 40. Its triple number on 40's book is given below.

| Tag at 23 | Triple $T+3$ | Triple $T+4$ |
|---|---:|---:|
| Bright | 32 | 56 |
| Dark or blank | 96 | 168 |

Each entry counts priority pairs. The [reader](read.py) uses no coordinates for the selection. In particular 38's **departure** is causally downstream of $K$ in both orders. In the ordinary book its signal reaches 23 before 40's. In the reversed book it reaches 23 after 40's.

## Two timing accounts of the same books

Take any nominal phase-controlled calibration reproducing the two books, with priority reordering only exact ties and leaving emission and arrival dates unchanged. This includes the [published pilot fit][fit]. Use the same opening, grants, directed travel delays, rule and timer settings when testing the alternative. The alternative must reproduce the same granted and signed histories. There is no requirement of a single flight length or common handling or recovery time.

* Keep the laboratories supported at fixed positions. Let $u=t-Z$ and let a signal from $i$ to $j$ add $\delta_{ij}=d_{ij}-(Z_j-Z_i)\ge0$ to $u$, with $d_{ij}$ its fixed chart delay. Require
  $$
  D=\delta_{38,23}-\delta_{40,23}>0 .
  $$
  For direct light in the [proposed chart][chart], 40 is vertically below 23 and 38 is on the horizontal ring. Then $\delta_{40,23}=0$ and $\delta_{38,23}>0$. More generally the displayed inequality is the only relative-length restriction in the proof.
* In the alternative account take the [positive conformal profile][fit] across the laboratory. Write $S$ for a primitive of $1/F$, normalized by $S(u)=u$ up to onset $u_0$. Thus $0<S'\le1$, strictly below one after onset, including the linear tail. At each supported laboratory $S$ advances by proper time. Require onset before actual receipt $K$ and after the opening and both initial sponsor grants.
* Sponsor 40 emits on a regular funded period in **proper** units in the alternative, with the same numerical period and initial date as in the pilot account. Its 600 credits above reserve suffice for every triple regardless of returns. Sponsor 19 and the workers can each use pilot or proper time for their specified waits. A worker spends eagerly up to three above reserve in a burst. With a backlog it waits until recovery. Otherwise it waits for both recovery and handling of the first intake enabling another payment. Later inputs can join but do not restart the timer. Grants enter immediately upon completion of the triggering intake. Use the same grants at the same book positions.

## Why the ordering changes

For each event $e$ let $u_e$ denote its nominal phase, and $\hat u_e$ its phase in the alternative. Then
$$
 S(\hat u_e)\le u_e .
$$
To see this, start at the opening before onset. Travel adding $\delta$ advances $S$ by at most $\delta$. A specified pilot wait likewise advances $S$ by at most its numerical length, and a proper wait advances it by exactly that length. The later of two eligibility dates preserves the inequality.

The induction is on the matched local operations and directed contacts. After each burst the available balance is determined by the book and grants. Greedy spending fixes the number of consecutive payments grouped into that burst, even if there is another burst before the next receipt. If the balance is exhausted above reserve, the first receipt or grant restoring spendable credit is identified by its position in the book. If it shares an intake with further receipts, they have the same date. Thus the preceding recovery and the handling of that enabling intake give the induction step for a new burst. A remaining balance needs only the preceding recovery. There is no freely adjustable wait in this argument.

**At 40's issues equality holds** throughout, since this sponsor uses proper time and is already funded. Name the selected departures $a$ at 38 and $b$ at 40. In the nominal calibration the reversal gives
$$
u_b-u_a=D .
$$
Therefore
$$
 S(\hat u_b)-S(\hat u_a)\ge D>0 .
$$
But $\hat u_a>u_0$ by the measured chain from $K$ and nonnegative phase advances. Throughout this last interval $S'<1$, hence $\hat u_b-\hat u_a>D$. Adding the respective flight increments puts the arrival from 40 **strictly later** than that from 38. This contradicts even the weak order in the reversed book.

This exclusion needs no measurement of the individual delays or of the pulse strength. It does need the direction inequality, an unchanged optical calibration and the identification of the funded oscillator at 40. A distinct detector order, compensating waits, or phase control at 40 can evade it. The tag alone does not supply a physical stress or establish the existence of a proper clock.

[chart]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/PREDICTION.md
[fit]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md
