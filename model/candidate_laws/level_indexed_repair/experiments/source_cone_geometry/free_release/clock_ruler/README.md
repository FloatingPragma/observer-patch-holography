# A working clock and radar ruler for two observers

H (…788046) sends a pulse to T (…788043). The detector pairs the first direct payment T receives from H with the first direct reply T sends back. Each observer records its own receipts. We assume those selected transfers take the same positive time each way and allow the reflector to wait before answering. Under that assumption one radar distance and one clock calibration per source preparation work on two previously measured volleys and on all ten new programmes that returned an echo on each Level 202 patch. Six of those ten produced changed journals. Two further programmes delivered the outward payment and ended without a reply.

### A ruler the two observers can actually use

Use one H receipt period as the time unit. Date H's receipt i at i and T's receipt j at o + qj. Hence q is the number of H periods occupied by one T period in this reconstruction. The two clock origins can differ. The selected one-way transit is d in the same units. A sender can use the two transferred tickets to separate propagation from the reflector's wait. Its radar range is half the timing-corrected round trip multiplied by its signal speed.

| Quiet source | T period q | T offset o | One-way transit d | Proper-time rate of T relative to H, if local ticks are identical standards |
| --- | ---: | ---: | ---: | ---: |
| C formed by its donor | 3/4 | 1/16 | 1/8 | 4/3 |
| C vacant | 21/16 | −57/32 | 1/8 | 16/21 |
| C filled directly | 21/16 | −57/32 | 1/8 | 16/21 |

These values were fixed before the four new pulse programmes. With the sketch's **supplied** convention of one Planck time per H period and a signal at c, the selected duration is about **6.74 × 10⁻⁴⁵ s** and H's radar range is **2.02 × 10⁻³⁶ m**. The complete original records admit every common d strictly between 0 and 1/6 for these selected crossings, with suitable clock parameters on each arm. Under the same unit convention the range is thus bounded above by **2.69 × 10⁻³⁶ m** and has no positive measured lower bound. Calling the chosen receipt phase one unit of physical modular time and identifying a pulse as a light signal are explicit premises. [Project unit convention](../../../particle_identification/joint/scale.py)

### Did it predict a new record?

At each of two widths, we changed the number of grants at the caller while keeping the two clocks running. All four donor-source programmes and three of four programmes on each control returned echoes. The three-grant pulse on each control produced one outward ticket and no reply. Neither source landmark participated, and independent bids before and after the volleys matched. The six changed answered journals reduce to four distinct exposure histories when the two controls are pooled. The four unchanged answered journals reproduce the old records. Exact elimination shows the entire previously allowed calibration region survives. The new books check portability across these budgets and add no precision.

The choice of signal matters. Requiring *every* direct payment, including administrative traffic, to take a single reciprocal time still works on the donor arm at q = 5/6, o = −1/4 and d = 1/24. Even permitting different fixed transit times in the two directions fails on each control across the original two volleys. The tables above use the two identified radar legs per volley. [Advance predictions](PLAN.md) · [New signed books](books.json.gz) · [Held replay](holdout.py) · [Rate and transit bounds](reciprocal.py)

### What if the rates are gravitational?

Suppose first that each station's receipt tick has a steady proper duration that survives the change of preparation. Allow T's intrinsic tick to be k times as long as H's. Write N for an observer's proper-time rate in their jointly reconstructed static account. Then N_T/N_H = k/q. Comparing donor formation with either control cancels k. The tabulated calibration gives a **7/4 increase** in T's rate relative to H. With only strict endpoint order and constant periods the allowed increase lies strictly between factors 1 and 3. A convention allowing instantaneous replies and simultaneous adjacent entries can permit equal rates without the positive-transit premise.

The 96-grant work survey, bought separately from the echoes, puts T closer to C than H. Their squared ranges to C are 374/288 and 385/288 respectively. A static attractive source added at C to an otherwise unchanged background would slow the nearer standard relative to the farther one if those ranges preserve physical radial order. The observed ordering gives the opposite sign under that identification. Source formation changes the recorded traffic even at the same current C price. The data do not require donor formation to add a static central mass. [Independent radial comparison](radial_sign.py) · [Free-release orbit test](../source_motion/PLANE.md)

There is an explicit static two-station description if a lapse is supplied. In H light-travel units on one dimension take the effective interval N(x)²(−dt² + dx²), with H at x = 0, T at x = d, N(0) = 1 and N(d) = k/q. A positive interpolation gives the selected null signals travel time d and the assigned endpoint clock rates. Adding A(x/d)(1−x/d) to N, with A positive, preserves both readings and changes the static proper length by Ad/6. Even exact endpoint rates and a radar distance would therefore leave that proper length undetermined. This construction describes the two clocks and selected rays on their common records. Other sites contribute constraints on their order. [Static optical geometry and redshift, Perlick §4.2](https://link.springer.com/article/10.12942/lrr-2004-9)

The [third-observer test](second_baseline/PLAN.md) transfers the one range scale to a second baseline before inspecting its echoes. From this directory run `python3 -ISB reciprocal.py`, `python3 -ISB radial_sign.py` and `python3 -ISB holdout.py`. The reference Python environment runs `python -IB acquire.py` to reacquire the held books.
