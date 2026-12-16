# Early and late charge readings

Freeze the [protocol](CROSSING.md) and [count inversion](predict.py).
Prepare the all-positive frame and first tag at both ends.
Use B, symmetric A+B and the two normalized columns (u,∓iσ·ν u)
for first tag u and unit face normal ν. Compare each launch
with its translated version. The first face supplies only the
two B and symmetric imaginary counts to the inversion. Its
real values are internal checks. The other two faces supply
the held comparison.

| Transfer | Real B or symmetric | Real positive | Real negative | Imaginary B | Imaginary symmetric |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 to 8 | .05798162 | .12825515 | −.01229191 | −.00034073 | −.00001550 |
| 6 to 0 | −.05798636 | −.10368081 | −.01229191 | −.00034068 | −.00001550 |

Use the separate unrounded home intervals from the replay.
The envelope after rounding here is .00000025 in the real
parts and .00000013 in the imaginary parts. All three missing
routes predict zero within .00000009. The wave calculation is
a numerical realization of the continuum experiment. These
windows cover the synthetic count error and omitted orders
in the wave forecast. They do not cover a transfer from an
unknown refinement, an error in the common neutral length
or an experiment on an unrefined bank.
