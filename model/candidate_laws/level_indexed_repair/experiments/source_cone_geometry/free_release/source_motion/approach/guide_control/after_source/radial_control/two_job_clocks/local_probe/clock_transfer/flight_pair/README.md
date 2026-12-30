# Two flight durations compared without synchronizing the clocks

**Observer 15 issues two probes 38 source marks apart. Their landings are 34 marks apart with a detour on the first flight, 38 with two direct flights and 42 with the detour on the second.** Separate calibration payments bound the relative clock rates tightly enough to establish which flight took longer, even allowing different rates on every preparation.

[Prediction and development controls](PLAN.md) · [Level 202 books](books.json.gz) · [Native acquisition](acquire.py) · [Ticket and rate checks](read.py)

## 2a · What was measured

On the [two-way clock apparatus](../README.md), keep the two previous jobs at the near fork. Add a pilot from 8 to the source 15. Every measured pilot deposit is retired on delivery. The three clocks count these payments separately.

| Mark | Payer | Reader |
|---|---|---|
| X | 8 | Source 15 |
| F | …788054 | Fork Y, …788051 |
| K | …788063 | Landing O, …788060 |

Release a single extra unit at 15 when P (12) hears its third mark from 25, and a second when P hears its 41st. Each probe runs under ordinary service to detection with no further grants to drive its travel. The launch event is the first actual issue at 15. The trigger is used only to prepare the shot. Each short path pays **15 → 12 → Y → landing**. The long path makes an extra eight payments from 15 back to 15 before that same route. Source 15 hears four X payments during the excursion. The first long flight reproduces every science contact and issue byte of the earlier five-motor record.

On the vacant ring the first long launch follows X mark 4, with its landing after K mark 8. The next launch follows X mark 42 and lands after K mark 42. Each mark number counts only the designated inlet. On both bypass histories the detector is also O. On the occupied ring the landing is at F itself. In this case Y's issue follows its numbered F mark and the landing at F precedes the issue of the next mark to Y. Those two matched tickets put each landing strictly inside one F interval.

| First / second path | Marks between departures | Difference of landing bin numbers | First duration minus second at equal unit periods |
|---|---:|---:|---:|
| Long / short | 38 | 34 | Between 2 and 6 |
| Short / short | 38 | 38 | Between −2 and 2 |
| Short / long, held test | 38 | 42 | Between −6 and −2 |

The results agree on widths 14 and 18, both source holdings, the ring and bypass, and both O funding programs. Withholding the next release removes the second flight while retaining the calibration replies. The successful source bids at 25 and C still cost two and either one or two respectively, as before each run.

**Guide control.** For a short first flight, spend a setup job at 15 to face P and collect its payment at 10. Between flights, after F mark 37, buy two jobs at P and two at Y (zero at Y on the occupied ring) to face the same landing again. At 15 buy two jobs to send the next flight straight to P. Buying one instead points to 10 for the held reversal. Setup recipients retire these payments. These are two separate releases on one continuing guide. The measured change can be caused by the route. It supplies neither a change in the velocity of one surviving body nor a momentum impulse.

## 2b · Independent rate bounds

Allow independent origins and positive constant periods $x,f,k$ for X, F and K on each trial. Give every transfer and every local succession strictly positive duration. To calibrate, buy one turn each at 15 and Y after F mark 11 and again after F mark 149. At each appointment both send to P before P's paid turn answers both. The reader checks just these calibration tickets and the O–Y pilot contacts to bound the rates. Neither probe's measured duration enters.

For $j=11,149$, the tickets give $X_j<F_{j+1}$ and $F_j<X_{j+2}$ by way of P. Thus the span from F12 to F149 fits inside X11 to X151. The span X13 to X149 fits inside F11 to F150. At O, an issue reaching Y before $F_j$ and a receipt from Y after it bracket that mark between K payments. For example, the vacant ring with 2,3,3 funding brackets F11 between K9 and K11 and F149 between K147 and K149. Across all preparations this gives

$$
137/140 < x/f < 139/136,\qquad 135/138 < f/k < 141/138.
$$

A common unit period fits every history. The reader checks a strictly ordered extension to every issue and receipt with X and F marks dated half a unit earlier than the corresponding K marks. This is one feasible assignment.

Let $d$ be the recipient's dating period, $k$ at O and $f$ for the F brackets. The inequalities give $1233/1288 < x/d < 6533/6256$ in either case. Let $m$ be the landing bin difference. The difference of flight durations equals the departure span minus the landing span, cancelling both clock origins. In units of $d$ it lies strictly between $37x/d-(m+1)$ and $39x/d-(m-1)$. Consequently it exceeds **541/1288** on the long-first run and lies below **−1709/6256** on the long-second run. No equality of outward and return times is needed. These numerical margins assume constant periods during each trial.

**How stable must the pilots be?** Even the sign test allows some drift. For each pilot take the largest gap between successive marks divided by its smallest gap, and let $R$ be the product of the three ratios. For example $137f_{\min}<140x_{\max}$ and $135k_{\min}<138f_{\max}$ follow from the same nested intervals. The opposite containments give $136x_{\min}<139f_{\max}$ and $138f_{\min}<141k_{\max}$. Thus $x_{\min}/d_{\max}>(1233/1288)/R$ and $x_{\max}/d_{\min}<(6533/6256)R$. Both signs are forced if $R\le256496/254787$. This allows each pilot's longest interval to be 1.002 times its shortest. This is a sufficient stability assumption. The unaided order of the tickets permits stretching the time inside one flight while preserving the order. A proper-time conversion and an independent length standard would be needed to quote physical speeds.

Use `python3 -IBS read.py` for the archive checks. Run `python3 -IB acquire.py` with the native dependencies to reproduce all 64 preparations.

A [marked two-way signal and a three-buyer survey](fork_echo/README.md) measure the range and bearing at both releases on this same fixed guide. A transferable calibration of Y’s pilot gives a bound on propagation even with its relative rate and origin initially unspecified.
