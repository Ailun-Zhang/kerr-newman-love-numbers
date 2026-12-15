# Independent checks of the physical octupoles

This implementation uses the orbit equations in diagonal coordinates, direct angular differentiation on a finite field and a matrix for each radial degree. It does not import the rational field solver or its tables. Its purpose is to detect errors in the coupled equations, the supported incident fields, the direct readout and the change of origin for the exchanged moment.

## Run

From the repository root use Python 3.12 with NumPy and assertions enabled.

~~~sh
python -B flow/independent/run.py
~~~

The driver starts the [growth program](orbit.py) and [exchange program](crossed.py) at prime 1,000,003 and repeats the exchange calculation at prime 1,000,033. It checks seven input choices at growth depth, a change of an independent incident decay, and fourteen direct and exchanged pairs to the first octupole decay. For each deep pair the two direct and five crossed residuals vanish. The final field includes exact modular solutions of the pure-electric common-zero equations. The two roots in this finite field cannot be identified with particular real solutions from this test alone.

For four modular zero tests in the second field the control calculation omits the shift back to the mass center. The resulting nonzero remainders are 188798, 55583, 999185 and 115862. With the translation the same four remainders are zero. These tests probe the [centered exchange law](../../work/loading/JOINT.md). Exact symbolic polynomial identities and real-root counting are given separately in [the octupole calculation](../octupole/README.md).

## What is tested

The background is charged. Each angular coefficient is sampled at 26 field elements. The solve uses monic harmonics through degree 22. At power zero in a crossed sector the polar constraint fixes a free ordinary acceleration. At every retained radial grade the equations are checked by substitution. The deep run uses the horizon response only for free linear decays, via the linear charge map and the flat oblate conversion. The second-order homogeneous data are set to zero. No cubic log law is imposed in the solve. In the basis of mean future and past waves, the total decay log must be $-K\alpha$. Removing the complete running applied wave leaves twice that number.

The two Wolfram files are optional calculation scripts. Evaluate each in a fresh Wolfram kernel from the repository root.

~~~wolfram
Get["flow/independent/hertz.wl"]
Get["flow/independent/static.wl"]
~~~

- [hertz.wl](hertz.wl) prints the two chiral calibrations, the rows that convert raw diagonal coefficients to separated harmonics and the two electric experiments. Omitting the incident dipole changes the problem and produces a spurious point near $(0.18251,0.60957)$.
- [static.wl](static.wl) contains an independent discriminant check, the Hertz conversion and a zero-spin reduction in different polar variables. Its final sections reconstruct the ten static-amplitude coefficients and contributions of the independent electric dipole. These two files print intermediate expressions for inspection and are separate from the 21 Boolean groups in the top-level Wolfram driver.

The modular tests check exact arithmetic at the stated samples. They do not prove identities on a real parameter interval or impose the global boundary condition of an interacting field.
