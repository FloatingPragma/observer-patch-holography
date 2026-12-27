# Can a private comparison carry a turn through a sharp repeat?

**Janus Normals · 1, 2a and 2b.** A change of probe directions makes a turn visible through ordinary verdicts. It keeps every repeat sharp. **It also breaks the conditional qubit prediction** on both turning services. The effect survives both implementations of the rule. The final law remains open.

[Plan](PLAN.md) · [Operation](law.py) · [Collider change](kernel.py) · [Second implementation](operation.mjs) · [Delivered records](books.mjs) · [Test](trial.py) · [Counts](results.jsonl) · [Checks](test_normals.py)

[A second service](PAIRED.md) uses both preceding directions to resolve ties. It restores a qubit description at a measurable cost in repeats.

## Why try perpendicular probes?

**2a · Bound on the original Janus v1 rule.** Call the first two signed directions $p,v$. Take an oblique pair, $s=2/\sqrt5$, $f=(v\times p)/s$. Keep the native pole menu, draw proportional to $|q\cdot u|$, and second sign $\operatorname{sign}(q\cdot u)$. Allow any memory to alter the first sign as a function of $u$ and the earlier book, independently of the final request $q$ given the pole and book.

Write $e_u$ for the probability of changing that sign and $Z=\sum_u|v\cdot u|$. Symmetry gives this same denominator at all requests. A repeated axis now reverses with probability $d=\sum_u|v\cdot u|e_u/Z$. Every native weight here is positive. Exact repeatability therefore forces every original sign, even with unlimited extra memory. This conclusion requires neither a qubit nor a proposed frequency.

More quantitatively let $R$ be the vector whose dot product with $q$ predicts the last verdict. Summing over the pole gives
$$
 R-v=-2\sum_u u\,\operatorname{sign}(v\cdot u)e_u/Z,\qquad
 |f\cdot R|/s\le 2\sqrt5\sin(2\pi/5)\,d .
$$
For an oblique pole $|v\cdot u|=1/\sqrt5$ and $|f\cdot u|\le s\sin(2\pi/5)$ by the pentagon. The two parallel poles contribute nothing transverse. Changing just an extremizing pair of opposite poles attains the coefficient. Thus the original probe rule has no room for a signal of this kind without repeat errors.

## 1 · What changes in Janus Normals

Use the fifteen unoriented normals to pairs of the six request axes. With both orientations these are thirty possible private poles. Every normal is perpendicular to two axes. Each request therefore has five perpendicular normals. The request directions and all contact frames stay fixed. For a request $q$ choose a signed pole $u$ with probability proportional to $|q\cdot u|$. Always return the two dot product signs as before, except at a tie in the first sign.

* With two distinct successive published signed directions $p,v$, the tie sign is the sign of $h(v\times p)\cdot u$ for hand $h=\pm1$.
* Otherwise, or for the fair service $h=0$, use a fresh fair sign. Reversing the pole orientation reverses both transmitted signs for the same draw of the fair bit.

Only the third answer can use two published directions. For an oblique pair the five tie axes project at azimuths differing from $f$ by multiples of $2\pi/5$ up to sign. No further tie is possible. When the request is parallel to $v$ the pole cannot be perpendicular to it. Hence a repeat is always exact. The signed update always agrees with the first sign against the selected pole, including after a tie.

The [reference scheduler](../janus/SPEC.md#settlement) still applies. The two earlier answers, local draws and the current request determine every next reply. An author never waits for another author's private answers. A seal, the union of sealed records and the stopping condition are unchanged. The same induction gives termination and identical books in any ready order with fixed draws. The stored versions do not enter the measurement.

## 2a · Predict the turn and its cost together

Represent a pole by a unit vector on its unoriented axis and average over its sign. Absolute projections on any request are $0,a,b$, five of each, with
$$
 a=\sqrt{(5-\sqrt5)/10},\qquad b=\sqrt{(5+\sqrt5)/10}.
$$
These follow by dividing the absolute scalar triple product of three request vertices by $s$. Its square before division is the Gram determinant $1-3/5\pm2/(5\sqrt5)$ for three different axes. The two five-element sets are the adjacent and nonadjacent pairs among the five remaining axes around the request. The sampler chooses the smaller amplitude group with probability $a/(a+b)=(3-\sqrt5)/2$, then draws a uniform member and orientation.

With fair ties the mean verdict on request $q$ is $q\cdot v$. The sum of the signed normals is parallel to $v$ by symmetry and its projection is $5(a+b)$. The extra sum from the five perpendicular normals has direction $hf$ and magnitude $1+2\cos(2\pi/5)+2\cos(\pi/5)=1+\sqrt5$ for a turning hand. Hence the new mean is
$$
 q\cdot R,\qquad R=v+hk f,\qquad k=(1+\sqrt5)/(5(a+b))=sa .
$$
A uniform last request gives mean signed reply $R/3$. The [planned](PLAN.md) score against the unit vector $R/|R|$ therefore has expected value $|R|/3$. Any qubit with the same twelve calibrated Pauli questions has a mean direction of length at most one before an independent final question. Even a mixture of such preparations conditioned on the earlier pages scores at most $1/3$. The turning services predict **0.36835**. This conflict cannot be removed by calling a different preparation the vacuum.

## 2b · Independent settlement and two collecting homes

Home 0 and home 19 or 79 recovered the same collection in each full run. Each author counted once. The hand was fixed by the preparation. Both readers used only signed pages. The table gives the means on oblique middle answers. The last column is a simultaneous 95 percent half-width rounded up for each of the three means, under the independent draw model across authors and releases. Repeats count both adjacent positions before the oblique cut.

| Homes | Hand | Repeats | Oblique | Along $e$ | Along $f$ | Along the predicted unit vector | Half-width |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | +1 | 3,493 | 8,465 | 0.00207 | 0.16160 | 0.36993 | 0.03943 |
| 20 | −1 | 3,442 | 8,575 | 0.00351 | −0.14821 | 0.36954 | 0.03918 |
| 20 | 0 | 3,410 | 8,566 | −0.00205 | 0.00861 | 0.33744 | 0.03920 |
| 80 | +1 | 13,392 | 34,177 | −0.00024 | 0.16035 | 0.36963 | 0.01963 |
| 80 | −1 | 13,703 | 34,117 | 0.00032 | −0.15797 | 0.36731 | 0.01964 |
| 80 | 0 | 13,553 | 34,199 | −0.00494 | −0.00326 | 0.33159 | 0.01962 |

All 18 predictions fit and no repeat reversed. Both sizes resolve the handed response from the fair control. Only the larger size resolves the excess over the qubit ceiling in both turning services. No handedness emerges from the repair in this experiment. It is a supplied choice. These records establish no transport of a field between homes, duration, gravity or particle. A description using more than the calibrated qubit would need a separate operational derivation.

## Replay

Set KERNEL to the [pinned directory](https://github.com/muellerberndt/large-defect-collider/tree/90b2466781e78db6ae7ede7be553e1c8151d2940/docs/kernel). With the repository Python environment and Node, run from the OPH root.

~~~sh
m=model.candidate_laws.janus_normals
d=model/candidate_laws/janus_normals
set -o pipefail
python -B -m "$m.trial" "$KERNEL" | diff "$d/results.jsonl" -
python -B -m pytest -q "$d"
~~~

The temporary kernel copy changes the private draw and the local sign operation including the check on the updated sign. It accepts no prepared tape. Every ordinary pulse, prefix, receipt, seal, delivery and stop runs in the Collider. The Python comparison uses a different construction of the normals and cycles between three ready orders by seed. The digest covers complete Collider lines in seed order with a line feed, including the book digest and the signed pages.

For a signed triple $p,v,r$, each [histogram row](readout.py) gives the three [table distances](../janus/split_reader/forecast.json) for $(p,v),(p,r),(v,r)$, the sign of $r\cdot(p\times v)$ and the count. The turn in this experiment uses the opposite cross product.
