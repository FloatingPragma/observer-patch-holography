# A second way to distinguish the three charged tags

The first pair of receivers measures a negative exchange sign with probabilities **0.01835, 0.58528 and 0.39637** on the three tags. Both stations give the same predictions. They need none of the [three detector ports](README.md). They do need a coherent loop comparison. Reversing that loop at fixed tag interchanges the last two work readings. No choice of a common energy zero and positive unit removes the reversal.

[Native exchanges](hand.mjs) · [Work calculation](hand.py) · [Readings](hand.json) · [Finite proof components](Hand.lean)

## Who measures which sign?

The [Collider receipt](tours.json) supplies the reciprocal contacts and the source on face 4096602096, release `20261203-electric-seams-v1`, Level 202, radius 7904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Address offsets in cyclic order are 1365534112, 1365534656 and 1365534032 at the source, then 1365534480, 1365534560 and 1365534160 after delivery. Use the same fresh compensated preparations and the same cyclic tags as in the [two-circuit comparison](README.md). Keep the tag convention fixed by the order of the transfers. The three components of tag $k$ on either register are $e^{-2\pi i j k/3}/\sqrt3$ for $j=0,1,2$.

First apply the closed comparison below. Next, on separate copies, interfere doing nothing with exchanging a given pair and read the difference output. Each path restores the relays. The exchange includes the recorded field shifts. Its negative sign has probability $|v_i-v_j|^2/2$ on normalized amplitudes $v$. Reading just the first pair suffices to separate the three predicted frequencies. The gap exceeds 0.18. At 512 independent trials on each tag at each station the two-sided Hoeffding radius with a union bound over the six proportions is below 0.084 at 99% simultaneous coverage. These are resolution estimates for repetitions. The archive contains contacts and sharp readings. The sign frequencies here follow from fresh coherent preparations.

## The loop and its calibration

Number the six rim positions in alternating source and receiver order from 0 to 5. The neutral sibling sits at 9 in the [contact list](tours.json). For each position in turn, bring it to 0, bring the sibling to 1, exchange 0 and 1, return the two by the complementary path, then undo both approaches. All six comparisons run on **every** input. Only one tested position carries charge. The resulting word $X$ restores all material and adds $a=+3$ on the six directed rim links and zero elsewhere in electric thirds. Its reverse adds $-a$. The [Collider replay](hand.mjs) checks this on all six words, the neutral traveller control, all three pairs at both stations and all deliveries. It checks Gauss balance after each word and both electric receipts on each of 4,758 exchanges.

Use one [declared field comparison](../../../SPEC.md#declared-construction) $U$ and its inverse, as supplied in the echo experiment. Appointments and prompt exchanges are part of the apparatus. The field step is one comparison of each participating observer. No service rank measures elapsed time. The magnetic factor commutes with the circulation. Thus
$$
D=U^\dagger X^\dagger U X,\qquad
D(E)=\exp\{-i(2a\cdot E+\|a\|^2)/108\}.
$$
Here $h=1/3$ and $\kappa=18$. The common quadratic term, any common opening displacement and a linear electric phase contribute only a common phase across the six alternatives. For a common field packet translated by each recorded word, the remaining field factor is the same packet with the same phase function on all arms. It cancels in the matched exchange tests. The electric means below use the printed reference with zero common field mean and any common variance subtracted.

The dot products $a\cdot E$ are $(-9,9,27)$ at the first register and $(0,18,36)$ at the second. Hence the phase increment from one position to the next is $-1/3$ on each register, and delivery contributes a common $-1/6$. This test uses neither a second circulation on the neighbouring face nor the historical angle. A tag test directly after the switch recovers the original tag with probability 0.927956. The switch can disturb the input.

## Weighing the same tags

Sum the three exchange probabilities. For $d=1/3$ this gives
$$
w_k=\frac32-\frac{[1+2\cos(d+2\pi k/3)]^2}{6}.
$$
The fixed-input-tag minimum over placement for the [six-word work comparison](README.md#can-the-same-carriers-be-weighed) is $b+w_k$, with $b=(115-3\sqrt{145})/72$. Indeed, the electric means at the two stations stay $19/18$ and $41/36$. The common delivery phase is absorbed into the optimal relative phase between stations. A further delivery phase of $\pi/3$ then costs 0.24913644 on every tag. The work excludes the controller.

| Observer comparison | Tag 0 | Tag 1 | Tag 2 |
|---|---:|---:|---:|
| First pair, forward loop | 0.018348 | 0.585279 | 0.396373 |
| Three pairs, forward loop | 0.108066 | 1.456365 | 1.435569 |
| Minimum, forward loop | 1.203555 | 2.551854 | 2.531058 |
| Minimum, reversed loop | 1.203555 | 2.531058 | 2.551854 |
| Minimum, switch disconnected | 1.095489 | 2.595489 | 2.595489 |
| Three pairs, neutral traveller | 0 | 1.5 | 1.5 |

The middle fraction of the full span is 0.984576 in either direction, against the [laboratory interval](../../../particles/standard_model/charged_lepton_comparison/nine_tags/readings.json) 0.05918764 to 0.05919364. A common zero and unit preserve this fraction. With the absolute reference kept, $0\leq w_k\leq 3/2$ gives a heavy-to-light ratio at most $(b+3/2)/b<2.37$ for **any** common phase gradient of this form.

**A reversal test for arbitrary gradients.** Let $H$ be any real symmetric work meter on the input words. For a diagonal switch $D$, reversal replaces it by $\bar D$ up to a common phase. Conjugation sends every feasible placement of tag 1 to a placement of tag 2. It preserves the expectation of $H$ after reversing the switch. This pairs the full sets of attainable work values in opposite directions. Write $x,y$ for two attained minima at one orientation. The reverse returns $y,x$. Equal tag-by-tag assignments across the two runs after respective positive scales $p,q$ and arbitrary offsets would imply $(p+q)(x-y)=0$. Thus no distinct pair is invariant. The [proof](Hand.lean) checks the phase cancellation, paired real readings, minima and calibration argument. It requires a fixed cyclic reader across runs. Reversing that reader as well would relabel the data.

An unrestricted work meter on the six input words becomes $D^\dagger H D$, preserving its entire spectrum. The fixed-tag minimizing inputs have nonzero variance under this operator. Averaging the operator over the three cyclic choices of launch origin removes couplings between different tags and preserves each restricted block. The [calculation](hand.py) verifies both statements. Averaging is another supplied operation. An observer can use the sign to compare prepared tags at two stations, while identifying a rest spectrum requires an independent energy standard and persistence under release.

## Without the inverse comparison

One forward field step by itself also changes the joint exchange sign. The magnetic factor commutes with the endpoint translations. With the printed sharp electric words and the declared quadratic phase, replace each component by $v_j\exp(-i\|E_j\|^2/108)$. This prediction uses the sharp limit, with no extra linear term. The first register has squared readings $(32,32,50)$ and the two rotating tags tie in the sum. The receiver has $(23,41,59)$ and gives 1.48753444 and 1.48488003. Putting one reverse circulation before the wait gives $(77,59,41)$ at the receiver and interchanges those two readings. This comparison depends on the opening field. The closed comparison above cancels that dependence.

## Reproduce

Run from the research checkout with the sibling Collider, Node 22+, Python with NumPy and Lean with Mathlib. The [echo replay](README.md#reproduce-from-the-rer-root) verifies the original ten addresses. Supply the mounted manifest to check its hash or omit that option for the portable check.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_11/echo
run='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904'
python3 -B "$d/hand.py" ../large-defect-collider --verify --manifest "$run/manifest.json"
proof="$PWD/$d/Hand.lean"
(cd Lean && lake env lean -DwarningAsError=true "$proof")
~~~
