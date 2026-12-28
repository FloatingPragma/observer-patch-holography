# Work and flow across one radial cut

Ada and Bea measured the work attributable to the link between radial bins 31 and 32 on ten directly loaded chamber standards. Two preparations with coherence on a neighbouring link had previously produced a work difference of 73.6403 under a uniform grating. The new mask gave exactly equal words on both of those preparations. A separate unmasked population counter confirmed the sign and size of flow across the selected cut. [Plan](PLAN.md) · [Earlier spill measurements](../README.md) · [Work journals](books.json.gz) · [Population journals](current.json.gz)

| Direct chamber preparation | Work, upper phase +i minus −i | Work, upper phase +1 minus −1 | Uniform grating, +8 minus −8 | Unmasked outward flow |
|---|---:|---:|---:|---:|
| Equal magnitudes, upper phase +i / −i | +255.9997 / −255.9997 | 0 / 0 | +122.7337 / −122.7337 | +128.0003 / −128.0003 |
| Equal magnitudes, upper phase +1 / −1 | 0 / 0 | −255.9997 / +255.9997 | 0 / 0 | 0 / 0 |
| Left spill / right spill | 0 / 0 | 0 / 0 | +73.6403 / +73.6403 | −0.0007 / −0.0007 |
| Upper population 9%, phase +i | +146.5238 | 0 | +70.2468 | +73.2627 |
| Upper population 9.17517…%, phase +i | +147.8018 | 0 | +70.8604 | +73.9017 |
| Upper population 10%, phase +i | +153.5993 | 0 | +73.6403 | +76.8001 |
| Opposite coherences on adjacent bonds | +181.0199 | 0 | 0 | +90.5101 |

Rounding included, the displayed work differences have absolute error below 0.0041 and the currents below 0.0031, in chamber units. The last control has equal and opposite imaginary overlaps on 30–31 and 31–32. Each work preparation used 230,854 native payments on the bounded six-station Level 202 carrier. Ada at 0 and Bea at 5 read all twelve words by their respective credits 25,405 and 51,546. On the separately prepared current exposures, each used 98,374 payments, with four words by credits 10,621 and 22,170. The sub-receipt dwells belong to the supplied numerical instrument. [Commissioned chamber](../../../../../../energy_closure/README.md)

## Which comparison selects the link?

Let \(z=\sum_\alpha \overline{\psi_{31,\alpha}}\psi_{32,\alpha}\) on a normalized load, averaging over any classical ensemble. Each upper phase multiplies *every* bin from 32 onward. Internal bonds on each side retain both of their amplitudes’ relative phase. Only the 31–32 term in the energy, \(2J\operatorname{Re}z\), changes. With real hopping \(J=-128\), the imaginary and real work differences in the table are respectively \(-4J\operatorname{Im}z\) and \(4J\operatorname{Re}z\). A load wholly to one side receives only an overall phase, so its survival readings coincide at every dwell. The unmasked outward population slope is \(-2J\operatorname{Im}z\). These identities require identical preparations across detector settings. They allow population outside the two bins.

For work, read rounded signed survival words at \(T=1/8192\) and \(T/2\), gain \(G=2^{23}-1\). On a spectral component of energy \(E\), the unrounded slope meter returns \(f(ET)/T\), where \(f(x)=[8\sin(x/2)-\sin x]/3\). Exactly, \(f'(x)-1=-2[1-\cos(x/2)]^2/3\). Integration gives the worst-case spectral bias \([MT-f(MT)]/T\le M^5T^4/480\) for \(|E|\le M=1024\). Add \(3/(2GT)\) for word rounding and \(10^{-6}\) numerical allowance per slope. The error on a difference is below **0.003974**, or **0.00000777** on either component of \(z\). For flow, compare the unmasked input and its conjugate on independent copies at \(t=1/16384\) and \(t/2\). The real generator makes their half-difference the odd part of the population signal. Its fifth derivative is bounded by \(128(2M)^4\) since the cut’s first commutator has norm 128. The two-dwell slope has error at most \(128(2Mt)^4/288+3/(2Gt)+10^{-6}<0.003041\). [Independent scorer](check_step.py)

A common source of at most two coherent components, satisfying the [three-mouth single and pair measurements](../../README.md) and transferring their phase into the selected bins, predicts an absolute work difference of at least \(256/\sqrt3\) on one admitted pair, or \(128/(3\sqrt3)\) per enrollment at measured throughput 1/6 with zero dark work. An incoherent route mixture with stationary calibration channels needs at least 9.17517…% wrong-side admissions to reach that target, even with spill. The mask, direct loads and phase reference were supplied here. Connecting an aperture flight to this comparison still requires measuring admission, wrong-side calibration and phase-preserving transfer on the same apparatus.

Run `python3 -I -S -B check_step.py` to read the archives. Reacquire with `python3 -I -B acquire_step.py` and `python3 -I -B current_step.py`.
