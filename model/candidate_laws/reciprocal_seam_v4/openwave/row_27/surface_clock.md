# Two senders time the same side of a triangle

**With prompt mirrors the two clocks recover six reciprocal leg times. One triangle has positive area in a flat reconstruction, but all four points cannot lie in that plane.** Change just the aperture at one holder and a timing difference shifts by one write. Even an unknown change of fixed delay there cannot explain the shift.

[Calculation](surface_clock.py) · [Receipt](surface_clock.json) · [Checks](test_surface_clock.py)

## 2a · Resolve the service wait

Use the [four disjoint ports](face_order.md#four-disjoint-apertures) A 2660 toward 3736, B 3763 toward 3762, C 3769 toward 3774 and D 3727 toward 3725. These simulated Level 4 follow-ups use release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. Hold the [wide release](../row_26/wide_push.md) at sweep 44 with its electric record and compensating exterior, retaining all outcomes. Start the field handoff with one free step per continuing write, including waits. There is no simultaneous moving matter in this comparison.

A or B launches a signed unit flux impulse at its own write zero and records outward electric readings. Use one or two [signed mirrors](port_clocks.md). Each buffers the sum of its readings since its previous service, including the current post-step sample. At its chosen phase modulo three it adds that sum times its fixed sign and oriented incidence row to flux, then clears the buffer. The [three-contact branch](../row_26/branch_clock.md) motivates this supplied service programme. No material hub operates the mirrors.

Average the home reading times the product of all independent fair signs, including launch. Sum this contrast over the three or nine possible service phases on matched copies, independently covering each mirror's local phase. Linearity removes the background for each stopped placement. The signs retain only paths using each mirror an odd number of times. The first contribution visits each once since each extra service costs positive travel time. Both orderings can turn immediately on some setting. With reciprocal first taps \(k_{ij}\) the single coefficient is \(k_{ij}^2\), the mixed one \(2k_{ij}k_{jk}k_{ki}\). Thus the orders reinforce even when they share a setting.

| Home | Single mirrors | First writes | Mirror pairs | First writes |
|---|---|---|---|---|
| A | B, C, D | 4, 4, 6 | BC, BD, CD | 6, 7, 8 |
| B | A, C, D | 4, 4, 4 | AC, AD, CD | 6, 7, 7 |

The smallest leading magnitude is \(16/66430125\) at A with CD, from phase pairs (0,0) and (2,2). The checks use exact leg taps throughout and independently replay this panel on the sphere with all 72 sign and phase settings over the 22-cell plus live mean. A threshold \(10^{-7}\) works at absolute error \(\le5\,10^{-8}\) on each summed contrast. This specifies a required resolution.

## 2b · Compare clocks without synchronizing origins

Assume stationary reciprocal, composable front times \(d_{ij}\), an exact count clock of duration \(c_i>0\) per write, one sender delay \(b_i\) independent of mirror choice, and **no remaining turnaround latency** after scanning the phases. For single and mixed counts \(t,m\),

\[
 c_i t_{ij}=2d_{ij}+b_i,\qquad
 c_i m_{i;jk}=d_{ij}+d_{jk}+d_{ki}+b_i,\qquad
 d_{jk}/c_i=m_{i;jk}-(t_{ij}+t_{ik})/2 .
\]

A obtains BC, BD, CD as 2, 2, 3. B obtains AC, AD, CD as 2, 3, 3. The common CD fixes \(c_B/c_A=1\). AC and BC then give zero sender delays, AD and BD check them and both senders recover AB as 2.

* In A units the flat BCD triangle has \(\cos\angle CBD=-1/8\). A alone admits a planar fit with unknown lag. Set \(B=(-1,0), C=(1,0), D=(-5/4,\sqrt{63}/4), A=(0,\sqrt{r^2-1})\), where \(47r^2+56r-112=0,\ r>1\). This gives \(AB=AC=r,\ AD=r+1,\ b_A=4-2r\). B's equal singles require \(AB=BC\), excluding this fit.
* In any flat fit of all six times B and D would lie on the perpendicular bisector of AC at heights of magnitude \(\sqrt3,\sqrt8\). Neither separation is 2. A round surface of radius \(4/\pi\) does work. Take A, B, C along three orthogonal unit axes and D along \(-(A+C)/\sqrt2\), using shortest arcs. These directions cannot fit inside an open hemisphere.
* A residual fixed wait \(w_j\) per turn changes the inferred side to \(d_{jk}+(w_j+w_k)/2\). Even both clocks then allow a plane. Put \(x=1/(\sqrt{2+\sqrt3}-1)\), take ABC equilateral of side \(x\), extend its altitude from AC through B by \(x\) to D, and set every sender and mirror delay to \(2-x\). This reproduces every primary onset in the table.

**Held port change.** Turn D toward 3724, leaving the holders unchanged. Only the two CD mixed onsets change, to 7 and 6 respectively. At A the difference \(m_{A;CD}-m_{A;BD}\) falls from 1 to 0. Both histories turn at D once. Even allowing D a new fixed latency, a point geometry with unchanged leg times and other delays predicts no change. The discrepancy survives errors below a quarter write on each of the four onsets. Unresolved sub-write times need separate bounds.

The result distinguishes specific port paths from a common holder ruler. Direction-dependent processing or a displaced aperture can change the fronts. The round fit alone establishes neither a physical curvature nor a source-dependent shift of light.

Run from RER with

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.surface_clock"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_surface_clock"
~~~
