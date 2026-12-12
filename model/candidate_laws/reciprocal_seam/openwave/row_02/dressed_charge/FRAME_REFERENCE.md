# Can a different store change the mass reading?

**Yes. Moving only the store gives a positive, zero or negative beat for exactly the same released charge.** After removing the measured electric cost the three beats agree with the neutral line. This identifies the reference dependence of the [open scale](FRAME_SHARP.md). It also rules out reading the first beat directly as the electron's rest phase on the declared Planck clock.

[Store transfers and counters](frame_reference.py) · [Independent checks](test_frame_reference.py) · [Closed guide](EMPTY_ARM.md)

## Three readings at one receiver

Use [the thirty open arms](FRAME_ESCAPE.md) on replicas of Level 4 of `20261203-electric-seams-v1`, seed 2026120113. Run manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Exchange the sixty uppers in the second and third store positions with existing vacancies. Use increasing vacancy order excluding the mobile paths, exits, neutral clock and register entrance. The program lists the donors. Every other stock and every field returns, with no change to the inventory.

At observer 10 prepare the lower in turn at 57, 62 and 50. Its distance along the storage route is $\ell=1,2,3$ transfers. Every active preparation has the same entrance, all three stores vacant and the same fields. The only difference between the parked references lies on the storage route. Each additional link carries three thirds of charge and costs $9/36$ energy units. The independent replay checks all ninety transfers and reversals.

Use the [early and late loading counter](FRAME_SHARP.md), replacing the single exchange by $\ell$ exchanges and the hold by $\ell$ holds. The early and late loading pulses pay the same sequence of transport costs. Only the entrance component of the early preparation overlaps the final late preparation. It holds at the entrance while the late alternative loads. Relative to the initial holds at storage the remaining phase is $\ell^2/12$, independent of the scanned delay. Subtract the measured zero-delay angle. Keep every click. At each delay use $2^{22}$ independent copies per quadrature, seed 2026120115. The same simultaneous 99% score bound covers these three panels. Results are in radians per comparison.

| Store | Phase interval | After removing the measured electric work |
|---|---:|---:|
| 57 | 0.08333220 to 0.08333412 | 0.16666553 to 0.16666745 |
| 62 | −0.00000084 to 0.00000108 | 0.16666583 to 0.16666775 |
| 50 | −0.08333432 to −0.08333239 | 0.16666568 to 0.16666761 |

At unit gain the predicted phases are $(2-\ell)/12$. In each case the corrected reading is $1/6$, the cost of the same exchange at the end of the guide. The neutral confined line has exactly that phase. At the second store, silence in the phase detector coexists with the same charge, occupation and exit statistics as at the other two. Thus localizing a charge does not force its measured insertion cost to be positive.

## General constraint from the empty node

Consider any such confined eigenline with nonzero amplitude at an endpoint, a single released contact there and zero amplitude at the adjacent node. Use unit gain and the same electric convention with integer link readings and no extra terms. That endpoint fixes the entire eigenvalue. Let $f_i$ be the oriented readings along the route from the endpoint to storage **before** moving the lower out of the endpoint. The signed difference between the endpoint and stored squared readings is $-\sum_i(6f_i+9)$. The endpoint exchange adds $1/2$. Consequently
$$
g=hW=\frac{6-2\sum_i f_i-3\ell}{36},\qquad h=1/3.
$$
Every nonzero such frequency has magnitude at least $1/36$ on the specified energy branch. An odd storage distance excludes zero. The result uses integer sharp fields, a single active endpoint bond and the measured work reference. Gap differences between other collective modes, noninteger backgrounds and other contact generators need their own calculation.

## A physical clock test

As an additional hypothesis, take the repeated comparisons to be continuing records of observer 10 under [c3 and c6](../../../CLOCKS.md), each lasting a Planck time $t_P$. Suppose the entire measured phase is the rest phase of a single electron, with no apparatus contribution. This predicts $g_e=m_e c^2 t_P/\hbar=m_e/m_P$. The [NIST CODATA values](https://physics.nist.gov/cuu/Constants/Table/allascii.txt) give $m_e=9.1093837139\cdot10^{-31}$ kg and $m_P=2.176434\cdot10^{-8}$ kg, hence $g_e\simeq4.18546\cdot10^{-23}$. These external numbers enter only after the inference. Changing the comparison value leaves every simulated frequency unchanged.

At 57 the result is about $1.991\cdot10^{21}$ times that phase. The [shaped](FRAME_SCALE.md) and [sharp](FRAME_SHARP.md) counters independently exclude the small reading on this reference. Adding any integer number of turns cannot reduce the magnitude of an angle already between zero and $\pi$. The uncertainty in the physical constants is negligible for this exclusion. The zero beat at 62 follows exactly from the Hamiltonian. Its finite counter by itself cannot resolve a difference of $10^{-23}$.

This comparison excludes the stated identification of the activation phase. A rest phase of a different observed excitation, or a separately established correspondence between records and laboratory clocks, requires new evidence. Making the measured storage frequency match the electron benchmark by changing the clock would use the benchmark as a calibration.

~~~sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.frame_reference
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_frame_reference.py
~~~
