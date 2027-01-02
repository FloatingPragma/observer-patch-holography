# A one-tick shift inside a listener's calendar

**2a and 2b · [Two listeners](LISTENER.md).** The two earlier endpoints move. At 4224 the selected receipt moves from pilot 10 on blank to 9 with 4650 loaded. At 4228 it moves from 9 to 10. A shift inside a nonlinear calendar can defeat the interval argument. One comparison on the blank preparation repairs it for a relative phase uncertainty of one tick. The recorded gates are available. Their relative durations remain open.

[Exact checks](phase_guard.py) · [A possible duration comparison](BOUNDED_SCAN.md) · [Signed books](listener.json.bz2)

## What the two listeners would compare

Keep opening 1477 low, placement 474962, the common twenty units, and the single launch at 4025. Compare blank with C, which also stocks 4650. Use only the receipt from 4433 at 4224 and from 4437 at 4228, as in the [original test](LISTENER.md#what-was-measured). Date each at the pilot in its intake. Label selection and attribution to a pilot are part of this comparison. The time of a particular receipt within that intake could differ.

Write the blank calendars as strictly increasing functions $f,g$ of the pilot ordinal. On C allow $f(k+h_L),g(k+h_R)$, with arbitrary additional additive origins. Relative phase shifts $h_L,h_R$ need not agree. Take $|h_L|,|h_R|\le1$. These are assumptions on calibration, including the size of the shift, rather than consequences of the books.

* At 4228 the shifted interval $[10+h_R,14+h_R]$ is properly contained in the blank interval $[9,18]$. This even holds for $-1\le h_R\le4$.
* At 4224 compare **two single steps on blank**. Require
$$
 f(10)-f(9)\ \ge\ f(14)-f(13).
$$
Then $[9+h_L,14+h_L]$ lasts strictly longer than $[10,14]$. For $0\le h_L\le1$ this is containment. For $-1\le h_L<0$ the gain $f(10)-f(9+h_L)$ strictly exceeds the earlier step. The loss $f(14)-f(14+h_L)$ is at most the later step.

Thus a change of one source spacing through fixed nondecreasing responses to that spacing still cannot produce both changes. Transfer from an absolute emission date through a nonlinear response is a different hypothesis. A changed relay delay, a change of calendar shape, an offset beyond the specified range or unequal subturn delays can evade the test.

The blank gates at 4224 are payments 9, 10, 13 and 14 from 4025, at local postings **21, 24, 37, 39** in ordinary priority and **21, 24, 37, 40** in reversed priority. The two step counts are therefore 3 versus 2, or 3 versus 3. A constant price per local posting satisfies the inequality. Those counts do not measure the step durations.

## Sharpness given only integer dates

Fix every integer value of $f$ and allow all strictly increasing continuous interpolations. If the earlier step is shorter by $d>0$, take $h_L=-1/2$. Choose positive $a,b$ with $a+b<d$, smaller than the steps $8\to9$ and $13\to14$ respectively. Interpolate through $f(8.5)=f(9)-a$ and $f(13.5)=f(13)+b$. Now C is shorter by $d-a-b$. Both listeners can report shortening. A single shorter source gap and two increasing responses can realize these two orders. The construction works for any allowed fixed negative fraction of a tick by moving the two inserted knots accordingly.

The comparison is therefore necessary and sufficient for the conclusion to hold for **every** interpolation consistent with integer dates and shifts in the given range. With only ordinal data one cannot infer the sign. For example unit prices everywhere except price five on $[13.5,14]$ give durations 6 and 5 on blank and C for $h_L=-1/2$. If the unknown relative phase can be arbitrarily large, the two intervals can be disjoint and any two positive durations can be assigned by a single increasing piecewise linear calendar.

## An alternative with randomized preparations

Suppose arbitrary phase, calendar shape and detector response vary from copy to copy. Assign blank or C independently of these quantities. Assume that for each fixed draw the same strictly increasing calendar would be used for either preparation, with any initial phase shared in that counterfactual comparison. Allow completely different draws at the two listeners. The original interval containment now holds conditionally on the draw. Any bounded strictly increasing duration readout has a larger expectation on C at 4224 and a smaller one at 4228, by averaging. A decreasing readout reverses both signs. The [bounded-strength test](BOUNDED_SCAN.md) provides one proposed decreasing mean.

This version needs neither a phase bound nor an observed phase. It excludes a common source change ordered in the same direction for every draw under stationary nondecreasing responses. A source whose change reverses sign between draws, or a preparation that itself changes the distribution of the phase, can escape. If the hidden laws across preparations differ by total variation at most $e$, any mean in $[0,1]$ can move by at most $e$ in replacing one law with the other. Include that allowance and simultaneous observation errors before claiming a resolved opposition.

Run **python3 -IBS phase_guard.py** beside [listener.py](listener.py). The checks read both priorities and budgets, and the muted-label control, on existing observations. They do not add a clock.
