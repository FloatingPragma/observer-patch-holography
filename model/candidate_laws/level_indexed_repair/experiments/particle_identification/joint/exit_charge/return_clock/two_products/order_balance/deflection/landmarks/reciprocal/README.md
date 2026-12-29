# Two-way transit from four local receipt orders

At both steered Level 202 catchers, X and Y paid two pilot signals each. W2 and W4 received both of theirs, then each used its deposits to pay two signals back to X and Y. Holding the outer guides until after the direct launches gave **near arrival first at all four receiving stations**. Clearing the outer guides earlier gave **far arrival first at all four**. Every directed payment, including its endpoints and payload, occurred equally often in the two trials. The pilot books also agreed across all eight original science preparations when the guide protocol was held fixed. [Landmarks and science captures](../README.md) · [Plan](PLAN.md) · [Bilateral books](books.json.gz)

The comparison uses each emitter's own departure order and each receiver's own arrival order. It cancels different waits before the return launch, including waits that depend on which signal arrived. It tests these paid pilots and their guides. The original steered surplus reached X or Y before the pilot experiment began.

### Which durations the observers can compare (2a, 2b)

Write A=X, B=Y, a=W2 and b=W4. The direct pairs are Aa and Bb. The guided pairs are Ab and Ba. Let $t_{ij}$ and $a_{ij}$ be the departure and arrival of the named pilot, and $T_{ij}=a_{ij}-t_{ij}$ its transit in any common timing that preserves local event order. No matched rates or clock origins enter the sign. Expanding the differences gives

$$
D_f=T_{Ab}+T_{Ba}-T_{Aa}-T_{Bb}
=(t_{Aa}-t_{Ab})+(t_{Bb}-t_{Ba})+(a_{Ba}-a_{Aa})+(a_{Ab}-a_{Bb}).
$$

Both senders pay the guided signal first. In the delayed-guide trial the last two terms are strictly positive on any timing where successive receiver credits are strictly ordered. The return leg has the same identity with the roles reversed. The summed **two-way** guided transit therefore exceeds the direct transit on that protocol. No elapsed wait from capturing a signal to sending a return occurs in this inequality. The two deposits at a return source are pooled, so no individual outward pilot is identified as the returning unit.

There is a sharper control. Let $D$ sum the outward and return contrasts and let $E$ sum the four local far-to-near **departure** intervals. The two guide schedules give $D_{\rm delayed}-E_{\rm delayed}>0>D_{\rm prompt}-E_{\rm prompt}$. Thus a theory with fixed route transit durations and fixed within-source departure intervals fails whatever the relative launch times in the two trials. If the source intervals can independently be held fixed, the delayed protocol has the larger two-way transit contrast. A receipt clock alone gives no common duration for one increment.

### What a spatial interpretation costs

Under the [common monotone Euclidean calibration](../README.md#what-angular-calibration-would-imply-for-momentum), the squared cyclic separations obey $s<t\le3s$ and $u=s+t$. At both Level 202 mountings the X-to-W4 pilot and the W2-to-Y return actually pay through W3. On each itinerary one of the two straight separations to W3 is $\sqrt{s}$, the other $\sqrt{t}$. Even with zero processing time, following either recorded itinerary requires at least

$$
\frac{\sqrt{s}+\sqrt{t}}{\sqrt{s+t}}\;\ge\;\frac{1+\sqrt3}{2}
$$

times the direct range. This follows because $(1+r)/\sqrt{1+r^2}$ decreases for $1<r=\sqrt{t/s}\le\sqrt3$. The two other far routes are at least their direct lengths. The four together therefore exceed four direct ranges by **at least 18.30%**; each W3 itinerary exceeds its own by **at least 36.60%**. These are geometric length bounds conditional on the shared range calibration. At a common propagation speed they are corresponding lower bounds on flight duration relative to a direct flight. Elapsed processing inside a guide may increase durations further. A mechanical speed or impulse for the original science surplus still needs its own ranging and timing.

### Replay and controls

| Mounting | Paid edges outward / return | Paid turns between legs | Far paths through W3 |
|---|---:|---:|---:|
| Level 202 A | 27 / 32 | 3 | 2 |
| Level 202 B | 27 / 32 | 3 | 2 |
| Complete Level 1 A | 29 / 28 | 0 | 1 |

On each mounting the two original source orders, two steering settings and current science source on/off reproduce the archived science receipts. Added relay hands were set before that run, outside the original twelve source and catcher sites. Vacant pilot relays then received the specified resident grants. The source with a third door between its two pilots paid that door too. Withholding all pilot grants leaves the entire outward address list unable to make a payment. On Level 202 the three separately funded inter-leg turns readied shared relays and one supplied the reserved vacant resident at W2. Both W2 and W4 then paid exactly two tasks without new grants to either launcher; a third attempt failed on each capacity-test fork. With both receivers funded by the outward leg, the return and its guides used no further grants. The specified complete Level 1 route needed no paid inter-leg alignment. These counts describe the selected [physical routes](routes.json). A minimal alignment cost for either sphere remains unmeasured.

Run `python3 -IBS read.py` for the independent bilateral decoder. In the simulator environment run `python -IB acquire.py` to replay the two Level 202 collars (10 and 12) and complete Level 1. [Reader](read.py) · [Native acquisition](acquire.py)
