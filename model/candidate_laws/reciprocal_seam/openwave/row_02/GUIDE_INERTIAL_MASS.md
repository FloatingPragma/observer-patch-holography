# What a guide observer can weigh

A small change in the charged stock's momentum changes its recorded energy. The curvature of that change gives an **inertial mass of 0.994 guide mass units** on the 18-port ring and **0.991** on the 30-port ring. This weighs the same charged stock that the collider released from each compact source and read at zero current. A zero-current energy measurement on either guide gave **16 energy units**. These two measurements answer different operational questions. [Saved translation and energy comparisons](charged-stock-guide.json) · [Inertial estimates and intervals](guide-inertial-mass.json)

## How the observer infers inertia

Prepare the same stock with five slight changes of its measured translation phase, centered on zero. The allowed step is \(h=2\pi/L\) on a guide of \(L\) ports. A separate translation interferometer checks the sector label. Each sector supplies counts of the exchange and sharp-load comparisons from which its energy is reconstructed. The bilateral difference \(D_j=E(+jh)+E(-jh)-2E(0)\) cancels any common energy zero. A quadratic dispersion at small momentum gives \(E''(0)=1/m_{\rm guide}\). The nearest-pair estimate uses \(D_1/h^2\). A five-point estimate uses \((16D_1-D_2)/(12h^2)\), which cancels the leading finite-spacing correction for a smooth symmetric band. This estimator uses the saved counts and fixed ring sectors without fitting a Standard Model mass. [Calculation](guide_inertial_mass.py)

| Booked guide | Nearest-pair inertia | Five-point inertia, joint 99% interval | Speed required by the 16-unit gap | Largest measured adjacent-sector slope |
| --- | ---: | ---: | ---: | ---: |
| 18 ports | 1.007 | 0.994 [0.937, 1.058] | 4.012 [3.888, 4.133] | 0.990 [0.934, 1.045] |
| 30 ports | 0.995 | 0.991 [0.895, 1.110] | 4.018 [3.797, 4.228] | 1.005 [0.908, 1.103] |

The intervals propagate the earlier simultaneous 99% detector bounds through the finite differences. Their scope is the finite estimator. Extrapolation to continuously adjustable momentum uses the independently registered guide band \(E(k)=16+1-\cos k\), which gives exactly \(E''(0)=1\). A free relativistic field in an observer's reconstructed spacetime requires a separate identification. [Guide selection, energy reconstruction and held-out relativistic dispersion test](COMPACT_LEPTON_TAG.md)

## What one mass unit means

Let \(a\) be the independently surveyed length of a guide-port step and \(\tau\) the proper duration of one unit of the controlled Hamiltonian exposure. Under the quantum phase conventions \(p=\hbar k/a\) and \(E_{\rm phys}=\hbar E/\tau\),

\[
 m_{\rm inertial,phys}=m_{\rm guide}\frac{\hbar\tau}{a^2}.
\]

With \(a\) in metres and \(\tau\) in seconds, this expression gives kilograms. The independently observed zero-current gap has energy \(16\hbar/\tau\). Assigning that gap a relativistic rest mass requires the effective observer's invariant speed \(c\) and a physical vacuum energy on this support. With those identifications the proposed rest mass would be \(16\hbar/(\tau c^2)\). If one sets \(c=a/\tau\), it becomes 16 guide mass units. The curvature measurement instead gives approximately one unit. A common offset per stock shifts the zero-current gap while leaving the measured curvature unchanged. [Clock and energy reference controls](COMPACT_THERMAL_WEIGHT.md)

To make the curvature mass and the 16-unit gap agree through \(E_0=mc^2\) would require an invariant speed near **4 ports per exposure**. The measured largest finite adjacent-sector slopes cluster near one. For this commissioned band the group speed is \(|dE/dk|=|\sin k|\), whose continuous maximum is one port per exposure. This restricts that particular identification of the charged band with light speed. The velocity of a neutral signal and the causal speed of the free observer network require their own timing comparisons. The present measurements establish inertia in a charged collider guide and carry no absolute electron mass assignment. [All sector slopes and translated angular comparisons](guide-inertial-mass.json)

From the reverse-engineering-reality root the reanalysis uses the saved guide receipt and the Python standard library.

```sh
python -m model.candidate_laws.reciprocal_seam.openwave.row_02.guide_inertial_mass --verify
```
