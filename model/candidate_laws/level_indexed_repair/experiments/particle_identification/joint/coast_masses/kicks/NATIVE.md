# Seven paid doses on one target, with the same two echoes

**Observer 2035 distinguished a repeating change in the reply of 2044 after independently counted doses.** When 2044 spent one unit per incident payment, its first reply changed with dose and repeated after three payments. When 2044 kept the deposits, its measured task capacity rose from zero to seven, yet **every station’s inquiry word** agreed across all eight doses. These are two preparations of one fixed contact on the complete Level 202 geometry. [Registered plan](PLAN.md) · [Bilateral books](books.json.gz)

### What the caller measured

One dose unit is a confirmed 2021→2044 payment. The funded source makes one full turn per unit. Each inquiry gives caller 2035 six grants, target 2044 four and the independent clock payer 2038 eighteen. The caller sends two questions to the same target. Before each target payout, 2038 makes a full turn and the caller receives one clock payment. The first payment back from 2044 closes the question. At that positive receipt the caller issues its second question. Both requests and both answers are matched at their endpoints. Permissions at the other stations are held during the experiment.

Let \(s\) be the difference in caller credits between the *issues* of the questions and \(r\) the difference between receipt of their answers. Use \(D^2=r/s\) throughout and evaluate the proposed proper velocity \(u=(D-1/D)/2\). All numbers in the table use actual receipts on one clock.

| Dose, spending target | \(s\) | \(r\) | \(D^2\) | Inferred \(u\) |
|---|---:|---:|---:|---:|
| 0, 3, 6 | 2 | 4 | 2 | \(1/(2\sqrt2)\) |
| 1, 4, **7 held** | 4 | 4 | 1 | 0 |
| 2, 5 | 3 | 4 | 4/3 | \(1/(4\sqrt3)\) |
| Every dose, storing target | 2 | 4 | 2 | \(1/(2\sqrt2)\) |

For example, relative to inquiry opening, the zero-dose caller issues on credits 0 and 2 and receives on 2 and 6. Every granted dose uses the same rule. Each spent dose advances 2044’s ready door once. When its first answer reaches 2035, that door has just paid the caller. Its next answer therefore takes three target payouts and four caller receipts, including the answer. At zero dose, turning only the initial target door by one or two places reproduces **all inquiry words** for doses one or two. On a disposable copy the target's first paid door confirms the same rotation. In the storage arm, disposable copies pay exactly \(k\) tasks without funding at dose \(k\), then refuse. One further grant funds exactly one more task. The payees confirm each success. [Independent reader](read.py)

Pilot 2038 independently counts how many target payouts each reply took. Its confirmed payments account for all variation in the caller’s echo ratio. [Pilot and joint reset comparison](RESET.md)

### What a common impulse would have predicted

The affine line through the measured \(u(0)\) and \(u(1)\) predicts a negative value at every dose from 2 through 7. Every observed value is nonnegative. Even allowing a fresh fit to all eight readings, **the smallest possible worst error is \(1/(4\sqrt2)\)** in these dimensionless units. Write \(A=u(0)=u(3)\). Every affine function satisfies \(f(1)=[2f(0)+f(3)]/3\), while \(u(1)=0\). If each error is at most \(\epsilon\), then \(A\le2\epsilon\). The constant \(f=A/2\) attains the bound on the whole panel. A fixed strictly monotone rescaling preserves the nonconstant repetition and cannot make it affine.

The positive time and work readings identify which part of this apparatus responds to the dose. A mass measurement requires independently established momentum transfer and freely coasting material before and after the impulse, with calibrated radar propagation and controlled turnaround. Equal grant counts alone calibrate neither an equal mechanical impulse nor its sign. A common acceleration from gravity would also require a different calibration from a common mechanical momentum increment on bodies of different mass.

Run `python3 -IBS read.py` to score the raw archive. With the candidate's native dependencies, `python3 -IB native.py` reacquires all eighteen preparations and compares the complete words on physical collars of radii 12 and 13. All active instruments and their neighbours lie in both interiors. [Native acquisition](native.py)
