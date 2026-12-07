# What can the same source predict about a clock, a returning mark and a released probe?

The two dimer owners can measure an energy shift with one probe and predict the response of a different, freely evolving material probe. The neighbouring load contact accounts for the measured response. The electric mark still takes two clock landmarks to return. The common geometric response of freely passing matter, clocks and light to the source remains open. [Matched source and calibration records](forecast.json) · [Clock and two-way signal](clock/README.md) · [Independent material release](matter/README.md)

## Predict the material reading from separate calibrations

The source is the stationary neutral-vacancy dimer at owners 82 and 94 on Level 2 or 1597173372 and 1597173375 on both Level 202 cuts. Its two members start with one recorded exchange parity. A different vacancy is prepared on the outer station of the adjacent two-site guide. Once released it evolves with the dimer, with no further commands to move it. A receiver checks for this second vacancy at the guide’s inner station. We compare the two recorded parity classes with the same initial source site probabilities. The release changes the apparatus. The light and spectroscopy results use separately prepared, matched copies of the named source and contacts.

1. Time the source transition on the local two-frequency hand. With the guide unoccupied by the probe, withdrawing the left load contact changes the source detuning from zero to −8. The intact dimer exchange magnitude is one. These are calibrated readings from the earlier three-axis acquisition. [Source spectroscopy](../stress/strain/spectroscopy.md)
2. With the separate guard reference in place, measure the probe guide’s own detuning and exchange using a fresh clock and stock-count bank. The guide detuning is −8 on Level 2 and zero on Level 202. The exchange is one on both. Changing the preparation tests a different guide baseline. This calibration uses only the guard block. [Raw calibration counts and simultaneous intervals](forecast.json)
3. Let the two vacancy indicators on the only shared load contact be $x,y\in\{0,1\}$. Its native energy is $k(x-y)^2$. With the probe outside, withdrawing the contact changes the source detuning by $-k$. With the probe free to arrive, the mixed energy difference is $-2k$. Any additive source or probe energy cancels. The two observers therefore predict the mixed contact energy of **−16** from the source shift of **−8**, without using an arrival reading. [Exact finite implication](Contact.lean)
4. In the basis (left/inner, left/outer, right/inner, right/outer), the calibrated diagonal is $(p+d-2k,d,p,0)$ up to an offset, where $d$ is the intact source detuning and $p$ the guide baseline. The certified preparation leaves one reciprocal exchange on each pair. The off-diagonal matrix elements for each single hop are minus half its measured exchange. Evolve this matrix to the *independently decoded* local clock intervals. Compare the forecasts with the withheld counts of the inner guide owner on each source parity. The full joint material generator serves as a final independent arithmetic check. [Forecast and held-count comparison](forecast.py) · [Native generator and couplings](matter/probe.py)

| Run and later hand appointment (about ½ in the port clock unit) | Predicted arrival, lower / upper source level | Observed arrival, lower / upper |
| --- | ---: | ---: |
| Level 2 | 0.757% / 0.520% | 0.756% / 0.520% |
| Level 202, radius 3,000 | 2.952% / 3.349% | 2.962% / 3.358% |
| Level 202, radius 7,904 | 2.953% / 3.350% | 2.959% / 3.354% |

Both source outcomes at both clock appointments on all three panels pass the forecast (12 probabilities). The 99% counting intervals for the directly measured parity contrast on the later Level 202 radius-7,904 panel give −0.5072 to −0.2841 percentage points, rounded outward. When the left load contact is withdrawn, the joint evolution factorizes and the probe still moves. The opposite sign seen at the later Level 2 appointment follows from its different calibrated guide baseline. These are simulated counts on commissioned instruments. A radius, universal free fall and a Newton coupling have no calibration in this two-site guide. [Raw counts and controls](matter/probe.json)

The finite calibration uses the neutral-sector spectrum of this particular law. The load term is an integer multiple of eight, electric energy is constant in this neutral exchange sector, parked hops cease acting, and the live one-vacancy swap has the same diagonal in both orientations. The isolated detuning therefore lies on an integer lattice in the calibrated unit. Its measured interval must contain exactly one allowed integer. The same single-bond exchange convention fixes the lattice for its amplitude. The source and reference stock spectra, the matter-run clock intervals and the held count comparison each have simultaneous coverage of at least 99% on their specified simulator ensembles. A union bound gives at least 96% for using all four blocks together, conditional on these preparation and phase-window hypotheses.

## Can the source response be a common clock-rate change?

Keep the initial parity record, apply the left and right contact changes for equal local dwells, and exchange their order on fresh replicas. The correlation of initial parity with the final vacancy side changes from +0.47709 to −0.47709. The final site occupancy alone is one half in either case. Three clock hands agree within their calibrated uncertainties, and the marked electric signal returns at the same two local landmarks in either direction. A scalar change of time acting on the original dimer generator preserves each initial parity. The contact operations change that generator in distinguishable ways. [Ordered contact experiment](clock/README.md)

## Which geometric comparison would decide more?

Take a controlled family of positive static metrics $ds^2=F(x)(-dt^2+dx^2+dy^2+dz^2)$, with $c=1$. These metrics have exactly the same causal order. Station A is held at $x=0$ and B at $x=1$, with $F=1$ at both. They agree on the rate of their clocks and a stationary round-trip duration of two. For the family $F=1-kx(1-x)$, a third station at $x=1/2$ measures a clock ratio $q$ and predicts $k=4(1-q^2)$. This comparison uses the supplied profile and leaves the moving target out of the calibration.

If $q=\sqrt3/2$, B emits a marked signal at its own time $\pi/3-3/4$ towards a probe previously released from rest at A. The free path on the calibrated branch is $x(t)=(1-\cos t)/2$. B receives the reflected mark at $\pi/3+3/4$. In the flat control the same launch returns at $\pi/3+5/4$. Both satisfy the same causal ordering of deliveries. A cubic profile with the same positive factor at all three stations also passes the stationary clock and light tests but changes B’s initial free-probe radar acceleration from −½ to −¼. An independent source profile or an additional range comparison is essential. The controls illustrate the discriminating observable on a specified geometry. Their metrics and light speed are inputs. [Exact geodesic and clock replay](conformal.py) · [Clock timestamps for the controls](conformal.json)

For the Reciprocal Seam geometry inference, the missing connection is a source change with independently calibrated common proper clocks, prompt light and a freely passing tag whose material contact response has been bounded. A theorem deriving the held moving echo from those native premises suffices. A single growing dependency order supplies the shared causal labels for this test. [History gluing and clock scope](../../../row_28/comoving_echo/shared_order/README.md)

From the research root run both independent reductions, then the mounted acquisitions in their component reports.

~~~sh
python -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity.common_geometry.forecast
python -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity.common_geometry.conformal
~~~
