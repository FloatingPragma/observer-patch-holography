# Weighing inertia from exchange records

The odds of a guide observer recording zero odd exchanges distinguish nearby momenta of the same charged stock. From those odds alone, the 18-port guide gives **1.00085 guide mass units** and the 30-port guide gives **0.99903**. Independent measurements which sum the exchange readings gave **0.99388** and **0.99094**. This construction allows a precise operational comparison between entropy response and inertial mass. [New exchange records](guide-entropy-inertia.json) · [Independent energy-curvature readings and units](GUIDE_INERTIAL_MASS.md)

## The source and the detector

The earlier two Level 13 births each supply a charged weak-lower stock to a closed guide whose links have reciprocal enrollment records. Issue exactly 4,194,304 groups of prepared replicas for **every** translation sector, with equal prior probability. Within a group of fixed momentum \(j\), address a Poisson number of independently chosen guide edges with mean \(3L\), where \(L\) is the number of guide ports. Test each edge on a fresh replica. The detector retains a group when all its exchange pointers read even. Comparing that acceptance across momentum sectors requires one collective count and the original sector label. The output includes the full click-count histograms. On both guides additional cohorts explicitly draw each random address, replica and binary exchange readout. The large ensembles use the identical Poisson thinning law. [Registered source and two guides](COMPACT_LEPTON_TAG.md) · [Sampling algorithm](guide_entropy_inertia.py)

Let \(p_j(e)=|u_j(e)-u_j(e+1)|^2/2\) be the Born probability for an odd exchange on edge \(e\) of a normalized one-stock packet. Uniform random addressing gives mean odd-click count \(\beta\sum_e p_j(e)\). The no-click frequency is its Poisson zero probability. The incident packets have equal prior frequencies and carry the same sharp-load energy. The preparation does not assign momentum-dependent Gibbs weights to the source. The exponential dependence is a consequence of counting randomly addressed local comparisons.

A separate comparator always records odd on one designated address and even on all the others. It measures the exposure as \(\widehat\beta=-\log P_{\rm ref}(0)\). With \(n_j\) retained groups for sector \(j\), the kinetic gap relative to sector zero is

\[
 \widehat{E(j)-E(0)}=\frac{\log(n_0/n_j)}{\widehat\beta}.
\]

This comparison also has a direct entropy meaning. Write \(q_j=n_j/\sum_i n_i\) for the retained sectors' distribution. Under an infinitesimal probability transfer from sector zero to sector \(j\), its Shannon entropy changes at the rate \(\log(q_0/q_j)\). That local entropy derivative yields the kinetic gap in this experiment. The source prior, grouping, exposure and retention rule specify its reference. [All sector frequencies and calibration counts](guide-entropy-inertia.json)

| Booked guide | Measured exposure | Kinetic gap at first negative / positive sector | Inertia from five sectors, joint 99% interval | Independent inertia |
| --- | ---: | ---: | ---: | ---: |
| 18 ports | 3.00502 | 0.06013 / 0.06036 | 1.00085 [0.98986, 1.01205] | 0.99388 |
| 30 ports | 2.99824 | 0.02187 / 0.02187 | 0.99903 [0.98402, 1.01446] | 0.99094 |

For example, sector zero on the 18-port guide retained all 4,194,304 groups. Its two nearest sectors retained 3,500,921 and 3,498,543 groups. The curvature estimate combines the four independently measured nonzero gaps at \(j=-2,-1,1,2\). Its propagated binomial intervals count the uncertainty in both retention and calibration, with a simultaneous 99% allowance for all 48 sectors and the two comparators. The intervals concern the finite five-point estimate. [Momentum and finite-difference definitions](GUIDE_INERTIAL_MASS.md)

These counts weigh the charged band's **inertia** in units of \(\hbar\tau/a^2\), given a surveyed guide-port length \(a\) and physical exposure duration \(\tau\). Common energy offsets, including the 16-unit sharp contrast of an occupied guide and a common one-stock chemical potential, cancel from all the measured ratios. Those ratios therefore cannot set the vacuum rest energy or an absolute electron mass. They demonstrate an observer-readable kinetic energy signal without having to infer the physical vacuum. [Rest-energy and reference controls](COMPACT_THERMAL_WEIGHT.md)

From the reverse-engineering-reality root, run

```sh
python -m model.candidate_laws.reciprocal_seam.openwave.row_02.guide_entropy_inertia --verify
```
