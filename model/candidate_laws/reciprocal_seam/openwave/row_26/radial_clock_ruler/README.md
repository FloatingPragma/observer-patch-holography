# Recover the exterior radius and mass from three clocks and two echoes

Three stationary observers can recover their three areal radii and the exterior mass length without an angular survey or a resolved gravitational pull. The inference applies on a verified static, spherically symmetric, positive-mass Schwarzschild exterior. It uses two identified prompt round trips timed on one proper clock and the rates of two other proper clocks compared on successive copies of the same direct signal. The receiver does not take a radius, a force reading or a fitted gravitational coupling as input. The Schwarzschild branch, including zero or independently negligible cosmological term at the claimed precision, and the proper-time and null-signal identifications are premises. [Formal algebra](RadialClockRuler.lean) · [Replay and measured comparison](receipt.json)

## The three observers' records

At A send two distinguishable marks over the same path to B. B compares their reception marks on its own clock and reflects the first at the identified arrival. A records its elapsed time from emission to return. Repeat at C. B and C are ordered farther from the source along one radial line on this branch. Relative date offsets and absolute emission times are irrelevant. The radar range is $x_i=c\,\Delta\tau_{A,\mathrm{RT},i}/2$, and the squared clock-rate ratio is $w_i=(\Delta\tau_{i,\mathrm{receive}}/\Delta\tau_{A,\mathrm{send}})^2$. A relay wait contaminates the radar range, and a change of apparatus duty contaminates the rate. Independently record turnaround and verify the clock calibration. The fourth-station timing is withheld in the control.

The decoder is independent of $G$. On this branch it reads the geometrized mass length $\mu$. OW-26 separately needs an independent material-source attachment and the OPH area-entropy normalization of $G$ at the same scale. With $\mu=GM/c^2$, the weak exterior predicts an inward release reading $a_r\simeq-c^2\mu/r^2$. The spatial part of the same reconstructed metric gives a separate light-bearing prediction. [Einstein and GEM implications](../rim_capacity/README.md#what-clocks-and-light-record-on-the-einstein-branch) · [Off-axis light test on the dust fixture](../../row_27/optical_transfer/ANGULAR_RADAR.md)

## Why two echoes fix the geometry on this branch

Use $c=1$, $f(r)=1-2\mu/r$, and $k=f(r_A)$. At a stationary receiver, $w_i=f(r_i)/k$. The sender's proper time on a radial null leg gives $dx=\sqrt{k}\,dr/f(r)$. Thus

$$
r_i=\frac{2\mu}{1-kw_i},\qquad
x_i=2\mu\sqrt{k}\,I(k,w_i),\qquad
I(k,w)=\int_1^w\frac{dv}{v(1-kv)^2}.
$$

For $1<w_B<w_C$, $0<k<1/w_C$. The observed ratio $x_C/x_B$ equals $I(k,w_C)/I(k,w_B)$. This function of $k$ is strictly increasing. For $k_2>k_1$, the ratio of the two positive integrands equals $((1-k_1v)/(1-k_2v))^2$ and is strictly increasing in $v$. The ratio of integrals on $[w_B,w_C]$ is therefore larger than the ratio on $[1,w_B]$, by integrating the strict comparison over the product of the two intervals. Adding one to the tail-to-head integral ratio gives the asserted monotonicity. Lean checks the pointwise comparison and proves that a strictly increasing positive weight increases the far-to-near integral ratio. The lower endpoint of the echo ratio is $\ln(w_C)/\ln(w_B)$ and the upper endpoint is unbounded. The observed ratio can therefore exclude the branch. On a compatible record the ratio fixes $k$, either echo fixes $\mu$, and all three areal radii follow.

One exterior receiver supplies one rate and one range. Every allowed $k$ then gives a different admissible mass and corresponding radii, so a third clock is necessary in this class of comparisons. Equal proper rates at distinct radii force $\mu=0$ on the Schwarzschild branch. In that flat case the prompt echoes determine radial differences. Moving all stations by the same coordinate radius leaves their radial echo and clock records unchanged. The method does not assign absolute radii in that case.

The same $f(r)$ supplies the proper radial shell measure $4\pi r^2\,dr/\sqrt{f(r)}$ on the static slice. An unrestricted conformal change between stations can preserve their records and change shell volume. Thus the inference fixes that volume only on the verified exterior branch. It supplies no proper volume inside the material source or replacement for the OPH branch-selection and stress premises. [Source and fixed-volume comparison](../shell_mass/POSITIVE_SOURCE.md) · [Smooth ambiguity with identical optical records](../guard_reconstruction/JOINT_EXTERIOR.md#which-theorem-would-turn-these-comparisons-into-gravity)

## Separate dust control

The synthetic fixture uses A, B and C at fixture radii 2, 4 and 7. The Hamiltonian detector acquires three stations' local mark records and both radar returns using the free-fall carrier's ingoing and outgoing speeds. The inverse reads only local elapsed ticks. An interval calculation checks each synthetic detector reading against the corresponding flight integral. The inverse encloses the root using the strictly ordered ratio and propagates a two-tick interval on every elapsed measurement (one tick is $10^{-8}$ fixture time units). The two arms use the deposited count law and fixture coupling $1/4$, with ordinary source count $1/3$ in each arm and extra overlap count $8/33$ in the held arm. No source count or fixture coupling is passed to the clock inverse. [Independent carrier action and source counts](../../../../interval_echo_published_records/spherical_dust/EXTERIOR_READER.md)

| Dust arm | Inferred mass length | Measured time on the fourth clock between the same marks | Measured prompt return to A from the fourth clock |
|---|---:|---:|---:|
| Ordinary | 0.0833308140–0.0833356786 | 1.03718733 | 19.74367393 |
| Extra overlap count | 0.1439373135–0.1439417994 | 1.06776308 | 19.52905456 |

Both fourth-station readings satisfy their predicted intervals at its independently specified fixture radius 12. Return time here is A's own interval, so the growing *relative clock rate* and shrinking A-clock duration are compatible. Those return times are not a Shapiro comparison against an established flat reference. A flat control gives unit relative rates and is recognized as degenerate. In a deliberately mismatched control the ordinary far echo is paired with the held arm's elapsed marks and held near echo. Its measured ratio lies below the smallest positive-mass ratio even after measurement uncertainty is included. The control can therefore reject a genuine disagreement between the two types of observation. Dust tests the implication and its discriminating power within its supplied metric. The dust fixture does not transfer a metric or coupling to Reciprocal Seam.

## Native observer check

Reacquire the two sphere measurements on the release `20261203-electric-seams-v1`. The receipt binds the manifest SHA-256 for the complete 320-observer sphere and each Level 202 cut. On Level 2 sender 88 uses receivers 89 and 234 on the near heads and 82 on the far head. On Level 202 sender 1597173358 uses 1597173346 and 1597173345 on the near heads and 1597173445 on the far head. All receivers separate two marks by four local booked updates in the 64 matched branch pairs on each level. Each resolves a deliberately inserted update. Side shutters distinguish which route contributes to a sender reading. A shutter contrast is not an identified prompt radial round trip. The archived terminal hand at 1597173346 dates a different contract. The other selected stations have no terminal hand. Replica oscillator phases establish a circuit timing calibration. The proper-clock hypothesis is uninstantiated.

The data thus specify which comparisons to acquire on the same weighed source. They supply no source-dependent areal radius, exterior mass or physical bearing. A second light reader that uses the same fixed booked clock and electric transfer cannot resolve the neutral switch at any size. An instrument needs a phase or time unit independently tied to the effective observer clock and a common transferable signal that verifies the same endpoints, rates and prompt returns. An independent Schwarzschild exterior or a broader theorem would remain necessary. [Native acquisitions and fixed-circuit proof](../guard_reconstruction/JOINT_EXTERIOR.md)

## Replay

From the research checkout, run the bounded stored-receipt check. Add the raw archive replay to reacquire the material and signal results from the mounted release. Check the Lean statements from the `Lean/` directory.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.radial_clock_ruler.replay --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.guard_reconstruction.joint_exterior --verify
lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_26/radial_clock_ruler/RadialClockRuler.lean
```
