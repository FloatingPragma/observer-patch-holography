# Two passive receivers see opposite apparent delays

**A lower phase changes how much of the pulse appears late at two neighbouring holders, in opposite directions.** The first hits stay fixed. A common change of reporting delay cannot reproduce the two traces. An ordinary exchange of the pulse across their shared link accounts for the full difference at the first changed stop.

[Passive records](pulse_delay.json) · [Calculation](pulse_delay.py) · [Independent replay and controls](test_pulse_delay.py)

## 2a · A comparison with equal leading displacement

Use the [undisturbed pulse](free_ping.md) at d=3, Level 4, release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. These are simulated follow-ups. Count continuing records from just after A, with B next. At that cut prepare the lower on 8,9 with \((L,R)=(1,1)/\sqrt2\) or \((1,i)/\sqrt2\), labelled + and i. The position frequencies and corresponding electric readings agree at this cut. Their pre-A preparations need not agree.

Hold fixed the signed source whose right edge is at 1942, slot 3. Write \(p=.05672549\ldots\) for its edge probability. Both inputs give the [first charge shift](../row_26/first_push.md) and the [paired return](material_ping.md) equal to \(p/128\), each on its own comparison. Leave out every intermediate read here. At one appointed age per fresh copy ask whether 1941 (slot 5) or 1949 (slot 6) holds 2. Keep every trial. The frequencies divided by p are

| Receiver and phase | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| 1941 + | 0 | 1/4 | 1/8 | 79/128 | 45/256 | 409/2048 |
| 1941 i | 0 | 1/4 | 1/8 | 79/128 | 42/256 | 407/2048 |
| 1949 + | 0 | 0 | 1/8 | 1/16 | 129/256 | 77/512 |
| 1949 i | 0 | 0 | 1/8 | 1/16 | 132/256 | 81/512 |

On equal sampling at ages four and five, the mean age among positive replies is four plus the late fraction. The fractions change from 45/203 to 21/100 at 1941 and from 129/145 to 33/37 at 1949. Each comparison cancels a constant positive reporting gain. These are sampled occupancies. They can count the same pulse at different appointments on different copies.

**Why the difference appears.** Write five serves 5–6. Pair each amplitude u with 2 on the left just before the turn with the amplitude v of its swapped word, including the electric write. The right probability after the turn is half the sum of the two earlier probabilities plus \(\Im\sum\bar u v\), since its new amplitude is \(((1+i)u+(1-i)v)/2\). The current term increases by \(3p/256=.00066475\ldots\). The left probability loses exactly this amount. As a control, record a single unread flag for 2 at 1941 after four on separate copies. This removes the cross term and leaves both age-five readings at \(87p/256\) for either phase.

## 2b · Which clock changes are excluded?

Subtract any independently known background. For each receiver and preparation start the trace at its first nonzero tap and divide by that tap. Write A,B for the two normalized + traces in receiver order and C,D for i. Each starts at lag zero with 1. This allows fixed positive gains specific to each trace.

Suppose the two receivers have arbitrary fixed underlying signals and each preparation passes both through its own common causal, time-independent convolution. This includes a common lottery of additional whole-count delays. The signals must have an onset, no earlier contribution and nonzero leading coefficients. Extra pure translations drop out at alignment. Even allowing signed kernels, associativity and commutativity require \(A*D=C*B\). But
\[
 (A*D-C*B)_2=3/32 .
\]
For a positive control, on one quarter of copies report the previous age's result instead, with zero before launch. Normalizing gives the common kernel \((1,1/3)\). The lag-one difference recovers the delay odds and the cross contrast vanishes.

Even 1941 alone rules out obtaining either observed trace from the other by an extra nonnegative causal delay mixture and constant gain. From A to C, the normalized kernel must have leading coefficient 1, yet \(C_3-A_3=-3/64\). From C to A set \(E=A-C\). Every positive-lag kernel contribution to \(E_3\) would give at least a quarter as much to \(E_4\), since \(C_{j+1}\ge C_j/4\) for j=0,1,2. Instead \(E_4-E_3/4=-1/128\).

Normalized errors ≤.001 per nonleading tap cost at most .006002 on the cross contrast and .0025 on the last inequality. The three quarter-ratio tests retain their signs. At the reported amplitudes absolute raw errors ≤10⁻⁶ suffice, since each normalized error is bounded by \((1+4.125)10^{-6}/(p/8-10^{-6})\). This requires correct onset bins and is a precision target.

The comparison distinguishes the phase response from the specified timing alternatives on the matched schedule. Receiver-specific reshaping, time-dependent clocks or coherent filtering before converting amplitudes to probabilities remain possible. No measured proper interval, changing light speed or bending follows from the late fractions.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$m.pulse_delay"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pulse_delay"
~~~
