# Equal material lengths give different aperture replies

**A and E each compare two responses at equal candidate distances. At both homes the second-to-first ratio differs by −1/27.** No common reweighting by face area restores the same three-write shape while retaining the unit faces.

[Numbers](equal_arms.json) · [Calculation](equal_arms.py) · [Controls](test_equal_arms.py) · [Matched face records and manifests](eleven_faces.json)

## 2a · The two comparisons

Use the first three signed face blocks U₁,U₂,U₃ from [the eleven-home extract](eleven_faces.py). These are simulated follow-ups on Level 202, sharp shot zero, held matter, one free field update per matched continuing write. The two cuts reproduce the same blocks. This is one test. No elapsed-time conversion from material returns enters.

| Home | Owner | Material labels (s,z) | Incident faces |
|---|---:|---|---|
| A | 1597177764 | (1,0) | 6,3,5 |
| B | 1597177784 | (2,0) | 6,7,3 |
| J | 1597177432 | (1,1) | 6,5,11 |
| E | 1597177737 | (5,0) | 9,8,6 |
| D | 1597177739 | (4,0) | 6,8,7 |
| F | 1597177414 | (5,1) | 9,6,10 |

On the proposed material ruler the coordinates are (a s, b h, b z), with a²,b²=(1±1/√5)/2 respectively, e=s mod 2, φ=(1+√5)/2 and h=e+(2e−1)φz. AB and ED have square a²+b²=1. AJ and EF have square b²(φ²+1)=1, dropping to a² on projection. F differs from H=1597177742. These coordinates are a hypothesis about the same names, independent of the aperture test.

## 2b · A prediction independent of speed

If every home acts like the same point reader in a homogeneous isotropic scalar model on that ruler, the replies on equal arms must have the same shape. Allow an arbitrary nonzero gain and whole-write delay on each arm. Compare from the first nonzero coefficient, dividing each trace by its own first. A common causal filter preserves the first unequal normalized coefficient by convolution.

Sum the calibrated primitive face responses with unit weight on each area-one face and √2 q on the shared area-two face 6. Equal dart weights before reciprocal square-root area conversion give q=1/2. Call the vectors vᵢ and take Yₜ(i,j)=vᵢᵀUₜvⱼ. The first block is identity, so all four first responses are 1+2q². Form AJ minus AB and EF minus ED. The shared face cancels exactly on the receiver side. The recorded next two differences before normalization agree within 10⁻¹³ per coefficient with

| Contrast | Write 2 | Write 3 |
|---|---:|---:|
| AJ − AB | −q/9 | −1/81 − 25q/81 |
| EF − ED | −q/9 | −1/108 − 25q/81 |

In each row the constant and linear columns over the two writes are independent. Even q=0 fails at write three. Conditional on the exact identity first block and entry errors at most 10⁻⁵ in the next two, each fitted coefficient changes by at most 8×10⁻⁵ by the absolute weights. The determinant is separately affine in its four entries. All sixteen error corners give determinants below −.00099 in both tests. This is a sensitivity bound on the blocks. There is no uniform lower bound on the normalized discrepancy as |q| grows.

**Independent cancellation of the shared face.** With common gain calibration, form (vᵢ−vⱼ)ᵀUₜ(vᵢ−vⱼ) from the two self and both cross readings. The weight q drops out at both ends. The four replies agree at 2 and 8/3 on the first two writes. On the third, the two differences are −1/405 and +1/324 within 10⁻¹³.

The apertures overlap physically, even on the first write. The comparisons reject the point-reader transfer with these filters. Direction-dependent apertures, unequal time filters or a different localization can account for unequal replies. Neither the projected ruler nor a normal displacement is thereby measured. In fact z=h(h−1)/φ³ on these eleven material labels, so a linear depth term alone admits a quadratic planar explanation.
