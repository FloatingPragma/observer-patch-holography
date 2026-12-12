# Can all four marks start moving together?

**Yes.** A shared kick moves the whole neutral packet. To first order it leaves every probability for the relative positions unchanged. In the retarded comparison every member responds inward. But changing one phase correlation reverses all four responses with no change in the kick readings, the observed positions at preparation or the opening work. This signal depends on how the receiver was made.

[Calculation](measure.py) · [Predicted means](readings.json) · [Checks](test_translation.py)

## Prepare three translates and the paths between them

The [fixed addresses](../body/NOTE.md) made an equal centre kick ineffective. Here A and B each use the same four disjoint [six-site rings](../../../groups/NOTE.md), one lower at the centre and three colours six pitches away, surrounded by upper singles. On every ring use three successive sites $v_{j-1},v_j,v_{j+1}$ called 0, 1, 2. Choose one orientation $j$ for the entire packet, independently at each end, averaging over all six. The four charges are $q=(-3,1,1,1)$ in thirds.

Each of 0000, 1111, 2222 places all four marks at exactly the same relative positions. Alone, the three words have no one-hop connections and therefore zero kick response. Join them through the words in $\{0,1\}^4\cup\{1,2\}^4$. This allows all orders of moving the four marks one site apiece. No mark gets two sites ahead of another.

* Give the three translates amplitude 3. In each block give words with two advanced marks amplitude 1. The odd layers, with one or three advanced, have amplitude $e^{i\pi/3}$ in the first block and $e^{-i\pi/3}$ in the second. Divide by $\sqrt{55}$.
* Mix equally with the complex conjugate, ignoring the preparation label. For the control use the same phase in both blocks before conjugation. Each word carries its own minimum electric field and the common c5 reference.
* Use the [isolated phase correction](../../../groups/SCANS.md#why-the-angular-sums-apply) at A between contacts and at B for the wait. This is commissioned coherent preparation. No observer samples the initial addresses on a release copy.

## Isolated recoil and the shape record

Let $F_i$ be the one-hop c5 visibility of tag $i$. Its 16 forward pairs have summed real coherence $h=12/55$. In each block the endpoint products for one tag sum to $(3+3+3+3)\cos(\pi/3)/55$. A counts the sum of the odd probabilities at all contacts of a member. After averaging orientations, a phase kick of $k$ along the first lattice axis gives

$$
 W_i(k)=3/2-hF_i(1+2\cos(k/2))/3,\qquad
 m_i^{-1}=W_i''(0)=[W_i(2\pi)-W_i(0)]/8=hF_i/6.
$$

The collective coordinate is $X=\sum_i m_i x_i/M$ with $M=\sum_i m_i=110.8382862$. A kick $e^{ik\cdot X}$ gives the same infinitesimal velocity change to every member since $F_i m_i$ is constant. Its six-orientation average is $k/M$. Each orientation has positive curvature because the two successive displacements are independent.

There is a stronger test. Count the landing probabilities of **all relative positions**, including unequal advances. On an isolated packet, the mixed derivative in kick and release hand of each directed probability transfer is proportional to the real endpoint coherence times $F_i m_i(k\cdot d)/M$ for the displacement $d$ of this block. At an interior word with $l$ advanced marks the incoming and outgoing weights match exactly,

$$
 l c_{l-1}=(4-l)c_{l+1},\quad (c_0,c_1,c_2,c_3,c_4)=(3,1,1,1,3).
$$

Only the three translates change probability and their sum stays fixed. Paths outside the support have no current at opening. Equal amplitudes fail the test. This proves a statement about initial probabilities on isolated copies. It gives no rigidity at later exposures or claim about every internal coherence.

## Remote comparison

A opens every incident exchange with the [common smooth schedule](../../../ASYMPTOTIC.md#one-schedule-for-every-receiver). B cancels centroid velocity with one two-component kick per orientation pair, opens all contacts with field advance parked and counts the four positions. Use the c3 record pairing and unit-gap exposure hands. Compare the derivative of initial acceleration in plateau rate $\epsilon$ at zero against the idle source.

A has one possible insertion at first order. Averaging the independent orientations gives coherent work $-hF_i/6$ per rim edge. At B every diagonal displacement sum vanishes by the three-neighbour mean. Distinct-tag two-step paths cancel in the centroid because each order has the same net write and the two intermediate offsets sum to zero. The tests enumerate all 372 directed opening hops and their shared landings. Each tag has just one surviving pair, differing by 0 versus 2 with the others all at 1. Its real coherence is $b=\cos(2\pi/3)/55=-1/110$. Its contribution is $b v_j/2$ times the real two-hop visibility. Averaging orientations gives $b v_j/12$ at each corner.

Thus the [angular and rest argument](../../../groups/SCANS.md#why-the-angular-sums-apply) applies. Opposite source settings invert all offsets within their individual rings and their signed edges. The centre dipole vanishes. The two leading residual detunings both reverse and the integrated linear kernel reverses, cancelling the mixed term. At zero drive, even in each orientation the mean source dipole is zero by permutation symmetry of the four site indices. The mean residual imaginary coherence and stop are $O(R^{-2})$. The rate derivative of the stop is $O(R^{-1/2})$ by the same bounded-window estimate, so its acceleration correction is subleading. At finite range the replay keeps both detunings for every spectator choice and differentiates the measured stop.

For outward unit direction $N$ the prediction in chart and exposure units is

$$
 -N\cdot\partial_\epsilon\ddot X|_0
 =\frac{\pi K^2}{128c R^2}
 \left(\sum_i 6q_i^2/m_i\right)
 \left(\sum_i (m_i/M)q_i^2(-b)F_i^3\right)
 +o(R^{-2})
 =\frac{1.75545\times10^{-8}}{R^2}+o(R^{-2}).
$$

The simulated means at comparison 334 use the periodic extrapolation in [mesh.py](../../../release/mesh.py). The last column changes the phase correlation. Switching B alone suffices because every one-hop source entry is unchanged.

| Face offset | Inward slope | Ratio to leading | Switched |
|---|---:|---:|---:|
| (32,0) | 3.40643e−11 | 1.9871 | −6.81286e−11 |
| (48,0) | 8.44301e−12 | 1.1081 | −1.68860e−11 |
| (64,0) | 4.38298e−12 | 1.0227 | −8.76596e−12 |
| (32,32) | 5.71514e−12 | 1.0001 | −1.14303e−11 |

The shortest range misses the leading prediction by nearly a factor of two. These simulated means have no counting noise or certified numerical remainder. In every setting the lower responds over seven times as strongly as any colour. The common recoil has not made the packet a bound body.

**Two independent checks on the interpretation.** The switch preserves all sharp probabilities, all one-hop entries and hence the entire kick curve. It takes $b$ to $1/55$, multiplying the response by exactly $-2$ even after the stop. Also, minimizing the isolated opening work over phases at fixed probabilities aligns every amplitude because all hop overlaps are positive. It doubles $h$ and gives the same positive $b$ as the switch. That selection gives an outward rate response. The independently measured recoil alone cannot determine this sign. No proper mass, persistent free motion or universal coupling follows from the result.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.translation
python3 -B -W error -m "$p.measure" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "${p//.//}"
~~~
