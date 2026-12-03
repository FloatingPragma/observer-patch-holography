# Which charged and neutral candidates are weak partners?

A single existing port turn can interchange the charges of a held lepton-like pair and of a held quark-like pair. Reading the occupation before and after the turn preserves the colour count. Across all 32 prepared fillings the four allowed pairs are

| Occupied colour levels | Charges connected by the same weak pulse, in units of $e$ | Standard Model comparison |
|---|---|---|
| 0 | $-1 \leftrightarrow 0$ | Charged lepton and neutral partner. A conjugate Higgs doublet shares the representation. |
| 1 | $-2/3 \leftrightarrow +1/3$ | Anti-up-type and anti-down-type quark |
| 2 | $-1/3 \leftrightarrow +2/3$ | Down-type and up-type quark |
| 3 | $0 \leftrightarrow +1$ | Charged antilepton and neutral partner. A Higgs doublet shares the representation. |

The three-colour orientation is the same in all rows. Fully occupied colour is a determinant singlet. Each signed quark doublet occurs in three colour components. These are partners under a calibrated weak operation. Physical flavour, spacetime spin and a freely exchanged $W$ require further observable information. [Charge, centre and Casimir measurements](QUARKS.md) · [Gauge theorem and limits](GAUGE_AND_MASS.md)

## What the observer reads

At each of two registered source geometries we commissioned the same experiment. Prepare a specified filling on interior ports, apply one fixed $\pi/6$ material pulse at port $p$, and read the total charge on the held preparation. Count each charge change. The five-level exterior filling and final charge reader are supplied apparatus. The original sphere runs contributed the addresses and available ports. [Source, seed, shot counts and code](weak_partners.py) · [Complete charge-change readings](weak-partners.json)

| Source geometry | Changed charge, one occupied weak level | Changed charge, zero or two occupied weak levels |
|---|---|---|
| Level 13, source 1,002,002 | 561,881 / 12,582,912 | 0 / 12,582,912 |
| Level 202 slice, source 1,431,127,786 | 561,787 / 12,582,912 | 0 / 12,582,912 |

The determinant of each occupied minor of the five-level pulse gives the full transition matrix. An independent calculation uses only the weak projector. With $w_{p,z}$ the axial component of the port’s unit weak direction, a singly occupied weak level flips with probability $\sin^2(\pi/12)(1-w_{p,z}^2)$. Summing inclusively over outgoing colours cancels the colour rotation. The two calculations agreed within $10^{-13}$ in every setting. The twelve-port average is **4.46582%**. With zero or two weak levels the charge is invariant under every pulse. Applying the opposite pulse also restored the full exterior operator to the identity in each of the twelve cases. The two source panels are independently sampled measurements of the same instrument. They demonstrate its predicted joint charge and weak response on both geometries.

From the RER root, replay with

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.weak_partners --verify
~~~
