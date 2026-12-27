# Two reference frequencies and a frozen interval

**Janus v1 · 2a and 2b.** A reader of ordinary three-page reports can keep one bit about the middle comparison and obtain two different modular frequencies. Their ratio is irrational. **The comparisons do not run this clock.** If the same random rotation time applies to both groups between the middle and last questions, exact repeats force that time to be zero. If the proposed clock includes the last reset instead, the reset changes a reading its generator would conserve.

This tests the [clock premise](../../SCORECARD.md) for a specified reader of one author's replies. It leaves proper time and the modular clock of a physical region open. The final law remains open.

[First plan](PLAN.md) · [Reader](read.py) · [First releases](results.json) · [Repeat plan](REPEAT_PLAN.md) · [Fresh repeats](repeat.json) · [Bounds](witness.py) · [Checks](test_clock.py)

## 2a · What the first two pages predict

For each signed report multiply the requested direction by the returned verdict. Call the three resulting directions $p,v,r$. Retain $p$ and just the sign of $p\cdot v$. Put $g=1/\sqrt5$. The [ordinary transition law](../../MODULAR.md) gives the following possibilities.

| Turn | $p\cdot v$ | Probability |
| --- | ---: | ---: |
| Straight | $1$ | $1/6$ |
| Acute | $g$ | $5(1+g)/12$ |
| Obtuse | $-g$ | $5(1-g)/12$ |

Within each row the azimuth averages to zero by the five turns about $p$. Pool the first two rows and keep the last separate. Their conditional means of $v$ are $b_+p,b_-p$, with

$$
 b_+=\frac{3+\sqrt5}{7+\sqrt5},\qquad b_-=-1/\sqrt5 .
$$

Discarding the bit gives $p/3$. Discarding $p$ as well gives zero mean. Which records are retained matters.

Use the [effective qubit for fresh Janus questions](../../MEASUREMENTS.md#the-full-page). For fixed $p$ and bit, the reference is $\rho=(I+b\,p\cdot\sigma)/2$. It predicts the entire next page. For request $q$, signs $x,y$ have probability $(1+xy\,b\,p\cdot q)/4$ with verdict $xy$. The question frequencies are uniform. The twelve requests distinguish the reference mean. The eigenvalues $(1\pm b)/2$ are both positive. The magnitudes of their log ratios are

$$
 A=\log\frac{5+\sqrt5}{2},\qquad B=\log\frac{3+\sqrt5}{2}.
$$

If $A/B$ were rational, positive integer powers of the two arguments would agree. Multiplying by the conjugate that negates $\sqrt5$ gives a power of 5 equal to 1. Thus the ratio is irrational. These exact values follow from the ordinary probability law. Finite samples cannot prove irrationality.

The algebra here consists of effective two-level questions with the retained labels classical. The label probabilities multiply both eigenvalues in a block by the same factor. They cancel from the log ratio. With convention $\rho^{-it}E\rho^{it}$ a transverse effect turns about $p$ with signed rate $A$ or $-B$. This follows by taking the ratio of the two diagonal phases on the off-diagonal entries of $E$. The effective matrix algebra is a choice of description. The [written journal](../../MODULAR.md#applying-the-oph-theorem) remains commutative. Its own modular automorphisms are trivial. No physical Hamiltonian or continuously adjustable sharp question has been inferred.

## What the last page tests

Let $q,w$ be its request and verdict. Read $w\,\operatorname{sign}(p\cdot q)$. This has expected value $b$ on parallel axes and $gb$ on oblique axes. Both distinguish the two groups without consulting the middle azimuth.

For a separate test of angular response, reveal $v$ on the oblique middle trials. Set $s=\sqrt{1-g^2}$, $e=(v-(p\cdot v)p)/s$ and $f=p\times e$. The two readings are $X=r\cdot e/s$ and $Y=r\cdot f/s$. Each possible last direction has transverse length at most $s$, so $X^2+Y^2\le1$. The last request is uniform, and the twelve direction outer products average to $I/3$. Hence $\mathbb E[r\mid v]=v/3$ and the mean readings are $(1/3,0)$. A fresh reply independent of the middle azimuth at fixed $p$ and bit would give $(0,0)$ by averaging over that azimuth.

There are two distinct proposals for where a clock might act.

* **Including the final measurement and reset.** Any rotation about $p$ preserves the longitudinal contrast $p\cdot v$, even if the angle is random. The last reset changes its mean from $b$ to $b/3$. This is an instance of the [conserved-reading test](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1728-L1745). The reset alone cannot be this evolution. A measurement that disturbs a separate clock remains possible.
* **Before the final question.** Keep the reference fixed. Allow the oblique input $v$ to rotate about $p$ through $A\tau$ or $-B\tau$ before the last request. Assume the same distribution of $\tau$ on the acute and obtuse trials, independent of that request, and the same final response to the rotated mean. Then $3\mathbb E X$ reads the mean cosine and $3\mathbb E Y$ the signed mean sine. In the actual law both mean cosines are one. The [two-frequency theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63) at appointment zero forces $\tau=0$ almost surely. This uses the exact transition probabilities. It holds for arbitrary support. Without the common distribution, different whole turns in the two groups are still possible.

Thus the two rates come from distinct conditional references. A common running clock is a hypothesis tested against their predictions. The result excludes that hidden evolution on this interval, without asserting that no time passes for either observer.

## 2b · What the two collecting homes recovered

Homes 0 and 79 agreed on the complete collections from 2,048 ordinary 80-home releases. All final words and run digests agreed with independent Python settlement. The two homes see the same evidence. Each of the 163,840 author triples enters once. The table gives means and simultaneous half-widths rounded outward. The horizontal and vertical rows use the oblique middle trials only.

| Reading | Positive group | Prediction | Negative group | Prediction |
| --- | ---: | ---: | ---: | ---: |
| Middle projection | $0.56729\pm0.00990$ | 0.56692 | $-0.44721\pm0.01816$ | −0.44721 |
| Parallel last question | $0.56424\pm0.02426$ | 0.56692 | $-0.44789\pm0.04433$ | −0.44721 |
| Oblique last question | $0.25339\pm0.01084$ | 0.25353 | $-0.20226\pm0.01990$ | −0.20000 |
| After reset | $0.18825\pm0.00990$ | 0.18897 | $-0.15039\pm0.01816$ | −0.14907 |
| Horizontal | $0.33383\pm0.01118$ | 1/3 | $0.33223\pm0.01816$ | 1/3 |
| Vertical | $-0.00110\pm0.01118$ | 0 | $0.00145\pm0.01816$ | 0 |

All twelve predictions fall in the [planned intervals](PLAN.md). Both sets of last questions exclude both the flat reference and the prediction obtained by hiding the bit. The two reset readings exclude unchanged longitudinal means. These statements use the independent preparation model and the stated 95 percent simultaneous bounds. The fixed replay checks the implementation.

[The independent repeat test](REPEATS.md) uses 4,096 further settlements to bound the nonzero intervals these readings could miss. A [sharp bound on copying](MEMORY.md) uses the same repeats to test all quantum instruments on the effective qubit. It separates the information in a written page from what that qubit can pass on.

## Replay

Set up the [pinned kernel](../README.md#replay). From the repository root run

~~~sh
d=model/candidate_laws/janus/split_reader
m=model.candidate_laws.janus.split_reader.fringes
node "$d/books.mjs" "$KERNEL" 49500000 2048 full | python -m "$m.read" | diff "$d/fringes/results.json" -
node "$d/books.mjs" "$KERNEL" 49510000 4096 full | python -m "$m.read" --repeat | diff "$d/fringes/repeat.json" -
python -m "$m.witness"
python -m pytest -q "$d/fringes"
~~~

The digests cover Collider lines with a terminating line feed per book. Each histogram row lists the three [table distances](../forecast.json) for $(p,v),(p,r),(v,r)$, the sign of $r\cdot(p\times v)$ and frequency. The table and orientation were fixed before testing.
