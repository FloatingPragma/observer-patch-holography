# A stationary charged shell with a measurable signed polarization

A single circular deposit from charged-family tag 1 can spread coherently over all twelve physical ports and remain there under native repair. Alice measured its fivefold angular bin, the cell serviced all thirty seams, then Bob measured the **same shell**. Every admitted material trial in both simulated stations returned the expected bin to both readers, for 5,590,969 preparations over the two hands. The calculated agreement probability, including successful passage through every intervening contact, is **0.999999999913**. Recording the occupied address before their experiment leaves every local polarization unchanged but reduces that probability to **0.095583**. The two signed bins correspond to +1 and −1 modulo five in material angular units. [Complete results](results.json) · [Original-start banks](counts.json.gz)

A radial survey of this shell gives precisely the angular pattern of a centered magnetic dipole on its symmetric limit. The tangential survey resolves a different field. The native polarization points along the same Cartesian axis everywhere. On the planted dipole, the meridional component reverses sign. Every oriented triangular circulation read also has zero imaginary mean on the real native address amplitudes. This rules out identifying this stationary material polarization with circulating dipolar magnetostatics under the tested meters. [Finite comparisons and controls](METHOD.md)

| One-shell reading after free service | Native model | Simulated lab A | Simulated lab B | Planted dipole model |
| --- | ---: | ---: | ---: | ---: |
| Direct radial coefficient | +0.083333 | +0.083328 | +0.083357 | +0.083333 |
| Direct meridional coefficient | +0.083333 | +0.083396 | +0.083378 | −0.041667 |
| Transducer radial coefficient | +0.041667 | +0.041779 | +0.041466 | +0.041667 |
| Transducer meridional coefficient | +0.041667 | +0.041704 | +0.041974 | −0.020833 |

The planted dipole’s direct meridional readings were **−0.041587** and **−0.041719**. The simultaneous 99% radii are at most 0.00801 radially and 0.00554 meridionally for the rows shown. Each coefficient is fitted to the difference between the two calibrated hands divided by two. The addressed donor supplies the positive hand. A proper half turn reverses the circular preparation for the negative-hand control. The transducer uses a fresh tracial probe in a sacrificial neighbouring slot. This measures signal pickup on a booked contact. The field of an untouched source outside the shell and its radial decay remain unmeasured. [Independent reconstruction](headline.py)

## Formation and scope

One tagged circular site and eleven identical real axial sites contain no initially shared address polarization. Select successive native positive crossed signs in twelve lexicographic sweeps. The release probability conditional on the archived tag is 0.083333333341, or 0.083333152926 per original source start. The exact target amplitude is equal at all twelve addresses. It gives a positive crossed sign at every native seam, and so the booked turn is the identity. On the actual finite release, the probability of **any future negative comparison** under any sequence of the registered seams is at most \(8.7353\times10^{-11}\). The first negative is a terminal failure of this protocol and its complete native branch is counted. The supplied preparation, filtering cost, timing and source selection are explicit. This is a twelve-port cell experiment on an archived L13 tag, with simulated counts. [Design](DESIGN.md) · [Finite survival proof](METHOD.md)

Observing the occupied site breaks coherent address protection. On a single fresh seam the two stations then recorded 116,196 negatives in 1,399,252 admitted tries and 116,185 in 1,398,143. Both observed zero negatives in the matched coherent-source banks. This control has identical one-port stocks. Across the twenty native faces the stationary source’s signed cyclic readings were between −0.00231 and +0.00141. A separately prepared circulating calibration on those same triangles gave the predicted values of opposite signs, with magnitude \(\sqrt3/2\). [Counts](counts.json.gz)

## Consequences for the three electron rows

- **OW-05.** A stationary oriented source and one-contact signed pickup are established. Its radial-only dipole assignment fails the meridional test and the spatial current meter gives zero. The Pauli-square theorem also requires a source-matched magnetic curvature of covariant spatial momenta. A static exterior dipole, measured Larmor response and gyromagnetic ratio remain open. [Pauli minimal-coupling theorem](../../../../../../Lean/EventAlgebra/PauliMinimalCoupling.lean) · [Official OW-05 clauses](../../row_05/submission/CLAUSES.md)
- **OW-06.** Two observers can follow an integer angular bin through free repairs on the same charged shell. In the supplied continuous common-rotation chart its occupied symmetric band has spin 2, 4, 6, 8, 10 or 12 with known weights. The expectation of the dimensionless Casimir is 46. A field-carried half unit in physical ℏ on an identified electron remains open. [Exact spectrum and operational scope](METHOD.md) · [Earlier two-factor readout](../field_readout_closure/README.md)
- **OW-07.** A physical fifth turn has a fifth power of +1 on the complete material chart. A known half-phase reference populates the odd bins of the ten-bin reader. The exact deterministic dark sector on all native seams is the symmetric tensor space. Its full spatial material turn carries no minus. Other sectors with recorded randomness and a larger gauge or occupation code require their own transport measurement. [Finite deck and occupation premises](../../../../../../paper/tex_fragments/DEFECT_PARTICLE_CLASSES.tex) · [Exterior selection theorem](../../../../../../Lean/Screen/ExteriorSelection.lean) · [Full-core exchange criterion](../../row_07/submission/CLAUSES.md)

The three full-credit claims remain open. The source and angular readings established here stand at their stated finite scope. [Official OpenWave criteria](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#simplest-test-per-criterion)

## Replay

Run the independent count check, adversarial tests and file-manifest check from this folder.

~~~sh
python3 -I -B headline.py
python3 -I -B test_dark.py
LC_ALL=C shasum -a 256 -c MANIFEST.sha256
~~~

Run the source-to-record acquisition from RER and the proof in its Lean checkout.

~~~sh
LC_ALL=C shasum -a 256 -c model/candidate_laws/mamenas_visser/openwave/row_06/dark_shell/SOURCE_FILES.sha256
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_06.dark_shell.measure
(cd Lean && lake env lean ../model/candidate_laws/mamenas_visser/openwave/row_06/dark_shell/DarkShell.lean)
~~~
