# Weighing binding with two photon readings

Ada measures the photon released when an identified neutron and proton bind. Bea measures the lowest photon energy that can separate the same bound species into a free neutron and proton. In the stated rest preparations, the **harmonic mean of those two energies is the binding deficit**. Neither nuclear mass is needed as an input. A positive capture energy alone already proves positive binding if the incoming relative kinetic energy vanishes, a single photon leaves, and recoil is accounted for. [Finite identities](Binding.lean)

**The laboratory precedent.** Dewey and Kessler describe measuring the wavelength of the approximately 2.2 MeV capture photon by crystal diffraction. They applied a recoil correction to infer the binding energy. Their reported binding energy is a derived quantity. The reciprocal test here adds an independently calibrated photodisintegration edge. [GAMS4 measurement](https://pmc.ncbi.nlm.nih.gov/articles/PMC4878341/) · [Original capture experiment](https://doi.org/10.1016/S0375-9601(99)00078-X)

The same tagged bound species can be weighed in a reversible electric gradient to determine its quadrupole. [Calibrated line shifts, six directions and a held test](quadrupole/README.md)

## The two rest preparations

Use rest energies in a common independently calibrated photon-energy unit, with \(c=1\). Write \(S=m_nc^2+m_pc^2\), \(d=m_dc^2\), and \(B=S-d\). Ada measures the capture photon energy \(K\) in the incident pair's centre-of-momentum frame as its **relative momentum goes to zero**. The recoil momentum of the bound daughter has magnitude \(K\), so \((S-K)^2=d^2+K^2\). Bea illuminates a **stationary** deuteron with a single photon. For photon energy \(E\) the invariant squared energy is \(d^2+2dE\). At the free-pair channel's kinematic edge \(T\) the outgoing particles have zero relative momentum in their own centre-of-momentum frame. They recoil together in Bea's frame. It follows that

\[
  2SK= S^2-d^2 = 2dT,\qquad
  B=\frac{2KT}{K+T},\qquad
  S=\frac{2KT^2}{T^2-K^2},\qquad
  d=\frac{2K^2T}{T^2-K^2}.
\]

For positive rest energies and \(K>0\), these equations require \(0<K<B<T\) and \(B<2K\). If a separate baryon comparison already measures \(S\), reserve Bea's entire scan as a held test. Ada’s prediction is \(T=SK/\sqrt{S^2-2SK}\), requiring \(0<2K<S\). Solving for \(S,d\) from both photon readings spends both inputs. The inferred \(S\) gives their constituent mass sum only.

**What the detectors must establish.** Tag the same ground-state bound species in both directions and the actual separated neutron and proton. Check single-photon capture, free-pair breakup, incidental emissions, target binding, spectator recoil and any supplied work. Measure changes due to incident motion or bound them. With a common boost, a photon detected along the pair’s velocity can have a different energy even at zero relative speed. With finite relative speed, the incident invariant exceeds \(S\) even in its own rest frame. On a moving breakup target the invariant is \(d^2+2E_\gamma(E_d-\mathbf p_d\cdot\hat n)\). These corrections require observer measurements of motion or an independently justified bound.

One identified breakup at beam energy \(E\) establishes **\(T\le E\)**. To identify the edge, reconstruct the limiting relative momentum of the tagged daughters or scan it with calibrated beam spread, acceptance, background and sensitivity to the channel arbitrarily near threshold. No clicks alone cannot exclude a suppressed or inaccessible channel. Two opposite capture photons can likewise leave the bound daughter at rest, giving a different energy per photon.

## Resolution and controls

These entries are **synthetic exact controls**, including the MeV-sized example. The independent units and rest masses remain to be established on the reference law.

| Input \(S,d\) | Capture \(K\) | Reverse edge \(T\) | Recovered \(B\) |
|---|---:|---:|---:|
| 11, 9 | 20/11 | 20/9 | 2 |
| 1878, 1875.776 MeV | 32610929/14671875 MeV | 32610929/14654500 MeV | 2.224 MeV |

In the second example the line and edge differ by **2.6353 keV**. With independent absolute bounds of ±1 eV on each, the deficit lies within 1.001 eV of 2.224 MeV, whereas the inferred \(S\) ranges from 1876.5766 to 1879.4255 MeV (rounded outwards). At ±2 keV the intervals overlap. The binding interval is still approximately 2.222–2.226 MeV, while physical solutions with \(T-K\) arbitrarily small have unbounded \(S,d\). Exactly \(T=K>0\) is incompatible with finite positive masses under the stated premises. A shared energy-scale error propagates to every energy; use joint calibration bounds when available. [Exact intervals and motion, threshold and multiplicity controls](binding.py)

**OW-16.** On an identified native neutron–proton pair, establishing these premises and the required capture would prove the binding inequality. The electric quadrupole clause requires an independently oriented electric probe of that same bound preparation. Two scalar photon energies have no orientation information. The current Level 202 work saving has a native routing explanation and supplies neither calibration. [Three-deposit control](../../experiments/particle_identification/three_deposits/README.md)

Run `python3 -IBS binding.py` here. From the RER `Lean/` directory run `lake env lean ../model/candidate_laws/level_indexed_repair/openwave/recoil_comparison/Binding.lean`.
