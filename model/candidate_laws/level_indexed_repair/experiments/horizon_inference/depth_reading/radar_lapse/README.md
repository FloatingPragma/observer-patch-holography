# Can the first echo predict the second pulse?

Observer 0 sends two questions six credits apart. At the far corner of the whole Level 5 screen the responder receives them six credits apart on its own clock. Its first reply costs two credits of local waiting. Observer 0 gets that reply 190 credits after asking. **If these hands ticked once per Planck time and these tickets were radial light between stations at rest in the proposed de Sitter geometry, the first exchange would predict only 1.96 credits between the two receptions.** Even allowing a full credit of dating uncertainty at every event, those readings disagree. [Native journals and controls](../README.md) · [Additional near-beacon runs](near.json.gz) · [Comparison protocol](PLAN.md)

| Screen and responder | First echo on 0’s clock | Wait on responder’s clock | Predicted spacing on responder’s clock | Recorded spacing |
|---|---:|---:|---:|---:|
| Whole Level 2, far corner | 16 | 2 | 3.88 | 6 |
| Whole Level 3, far corner | 40 | 2 | 2.82 | 6 |
| Whole Level 4, nearby | 4 | 2 | 5.9955 | 6 |
| Whole Level 4, far corner | 88 | 2 | 2.31 | 6 |
| Whole Level 5, nearby | 4 | 2 | 5.9989 | 6 |
| Whole Level 5, far corner | 190 | 2 | 1.96 | 6 |
| Level 202 local patch, nearby | 4 | 2 | 6 to this precision | 6 |

Each credit dates a local receipt. The responders at Levels 4 and 5 are homes 2 and 128 or 512, respectively, with three paying contacts each. Switching the responder preserves every issue and receipt at 0 with the marker bits erased. Delaying the reply by three additional responder credits adds three credits to the caller’s echo on every opening. The tables of intervals and the forecast include both reply protocols and whole Levels 1 and 2. [All fifteen comparisons](readings.json)

## An observer’s radar test of the vacuum interpretation

Let \(R=\sqrt{20\,4^L P/(4\pi)}\,\ell_P\) with \(P=1.631\). Identifying that radius with the central observer’s horizon is a hypothesis. Suppose both stations have calibrated proper clocks and the responder stays at a fixed areal radius \(r\) from the central caller. A radial light signal takes central proper time \(Rx/c\) one way, where \(x=\operatorname{atanh}(r/R)\). This follows by integrating \(dr/[c(1-r^2/R^2)]\) along the radial null path. The responder’s proper time between successive receptions is the central emission interval times \(\lambda=\sqrt{1-r^2/R^2}=1/\cosh x\). These relations concern the two stations’ readings. [Static de Sitter metric](https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S4.html) · [OPH shell and horizon theorem](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean)

Now give each payment credit the same proper duration \(t_P=\ell_P/c\). Write \(T\) for the caller’s issue-to-return interval and \(b\) for the local wait between the responder hearing and answering the **first** question. In these units the observed echo fixes \(x\) from

\[
T=2(R/\ell_P)x+b\cosh x .
\]

The right side increases strictly for \(x\geq0\). The first echo and the responder’s wait therefore give a unique forecast for the **second** reception, six times \(\lambda\). No radius, clock offset or redshift is fitted to the second pulse. On the Level 202 local path the forecast fractional shortfall is \(4.66\times10^{-123}\), well below one credit. Only a neighbourhood around these two beacons was run there.

**Allow for the resolution of each clock.** Put each event anywhere between its recorded credit and the next one. Either six-credit interval can range from five to seven, so the lapse must satisfy \(5/7\leq\lambda\leq1\) under the static model. Let \(H=2(R/\ell_P)x\) be the round-trip travel time in caller ticks, excluding the reply wait. The first echo gives \(H\geq T-1-(b+1)/(5/7)\).

A tighter measurement pairs **question 2 with reply 1**. Write \(s_2\) for the time 0 sends that question and \(t_1\) for the time 0 hears that reply. Write \(h_2\) for the time the beacon hears question 2 and \(a_1\) for the time it issues reply 1. Each difference below uses one clock. In caller units the beacon’s interval is divided by its lapse. Subtracting the two local dates cancels the beacon’s clock offset. Adding the central interval then leaves the time in flight on the two opposite legs:

\[
H=(t_1-s_2)+(h_2-a_1)/\lambda .
\]

At the Level 2 corner the prompt books give \(25-15\) on caller 0 and \(22-18\) on the beacon. After allowing one credit on each difference, \(H\geq9+3/\lambda\geq12\). The delayed books give \(28-15\) and \(22-21\), hence \(H\geq12\) there too. For either protocol, a lower bound \(H\geq D\geq0\), together with \(\cosh x\geq1+x^2/2\) and \(\pi>3\), requires

\[
\frac57\leq\lambda\leq\frac{1}{1+3D^2/(40\,4^L P)} .
\]

Using both measurements gives upper bounds of 0.708, 0.518, 0.442 and 0.392 (rounded up) at the far corners of **whole Levels 2 through 5** for both waiting protocols. All are below 5/7. For Level 2 the exact upper bound is 1631/2306. The Level 1 corner, the near beacons at Levels 4 and 5 and the local Level 202 beacon pass this necessary inequality; that alone leaves compatibility undecided. [Exact fractions and local intervals](readings.json) · [Journal decoder and calculation](read_radar.py)

**Which assumption failed?** The tested combination includes stationary beacons, propagation as direct radial light without routing delay, proper-time calibration of the hands, the exact vacuum description and the horizon assignment. The recorded discrepancy does not select a unique cause. The repair’s payment routing already gives the six-credit spacing. A physical horizon identification still needs a light and clock standard established independently of the radar fit. The nearby Level 202 reading cannot distinguish that horizon from a much larger one on this apparatus. A late astronomer’s cosmological redshift uses sources with their own motion and a separate calibration.

Run the native check with NumPy and a C compiler, then verify the archives using only the standard library.

```sh
python3 -I -B beacons.py
python3 -I -S -B read_radar.py
```
