# Which charged-lepton masses fit the repeated return?

**On the original optical work mount, X received 12,288 payments from J and returned 4,096 to J. Each return paid for a job at B.** This is one uninterrupted exposure after the catch from station 1940, with eight fresh grants at J per cycle. No further grant was admitted at X. One optical circulation sense was tested at Level 202 on collars 3 and 4. Every working holding and ready door returned to its opening value after each cycle. The six local books continued accumulating, and the collectors retired the proceeds. The complete 98,304 signed issue and receipt entries agree between collars. [Plan](PLAN.md) · [Signed books](books.json.gz) · [Native replay](acquire.py)

| Completed cycles | J→X receipts | X→J returns paying B | Charged-lepton beam → target assignments passing the mass bound |
| ---: | ---: | ---: | --- |
| 32 | 96 | 32 | electron → muon, electron → tau |
| 207 | 621 | 207 | electron → tau |
| 4,096 | 12,288 | 4,096 | None |

Each cycle also records three jobs at B in total, three at C, one at D and one at R. The native run checks every service’s words and both observers’ local ordinals against the first eight grants in the original archive. The [independent reader](read.py) reconstructs each purchase, checks the six raw books and reconciles all three cumulative cuts. In the original matched control, intercepting the X→J return removes the B job; replacing the intercepted unit at J restores it. [Return controls](../README.md)

### What would this say about particle masses?

Suppose a single passive target of fixed mass $M$ starts at rest and survives. In each cycle three projectiles of the same positive mass $m$ arrive at one common velocity. Three of the same species leave and one is genuinely backward in the lab. If the target and projectiles exchange four-momentum only with one another, the beam-frame energy budget requires **$M>Nm$ after $N$ cycles**. The guide’s physical impulse, a backward lab bearing, beam velocity, and identification of each outgoing and incoming species are premises of this interpretation. The detector records establish the payment counts and the repeated funded job. [Finite kinematic theorem](../RecoilCycle.lean) · [Physical bearing checks](../bearings/README.md)

The measured ratios are $m_\mu/m_e=206.7682827(46)$, $m_\tau/m_\mu=16.8170(11)$ and $m_\tau/m_e=3477.23(23)$. Those values produce the table, with ample room for their uncertainties. Same-mass assignments and heavier-projectile assignments already fail the first cut. The last cut thus excludes the particular massive-beam scattering account for **every ordered pair of known charged-lepton species**, including antiparticles with the same masses. If the guide supplies energy, even the most favourable assignment, an electron beam and a tau target, needs more than $(4096-m_\tau/m_e)(\gamma-1)m_ec^2$ of net outside energy in the beam frame. The coefficient is $618.77(23)$ at the CODATA value, and remains above 616 across ten stated standard uncertainties. A change of species or a different physical scattering angle would also change the test. [NIST 2022 CODATA ratios](https://physics.nist.gov/cuu/pdf/all.pdf#page=3)

With freely varying incident energies, the [first-recoil bound](../VARIABLE_BEAM.md) uses the measured side bearings and binary elasticity at each payment. It leaves all massive assignments testable with a single independent speed reading.

A photon probe on an electron target remains a distinct possibility. For collinear massless incident radiation, a strictly surviving isolated target, and one exactly backward photon per cycle, the sum of energy minus forward momentum gives $2\sum_i E_{\mathrm{back},i}<Mc^2$. Adopting $Mc^2=511$ keV would put the mean energy of the 4,096 backward photons below **62.37793 eV**. The same returning receipt [can replace the original caught work unit](../return_price/README.md). Its contribution to physical radiant energy remains open. [Constructive photon alternatives](PHOTON.md) [Return-energy measurement](../../returned_energy/README.md)

Run `python3 -IBS read.py` for the signed records and mass comparisons, and `python3 -IB acquire.py` to reacquire both native collars.
