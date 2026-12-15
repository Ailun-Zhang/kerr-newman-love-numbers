# Four-dimensional checks of two Kerr response reversals

**Alan Zhang**

Two purely electric experiments on a neutral Kerr black hole test a distinction between a separated wave and an applied Cartesian multipole. Write $\chi=a/M$, $u=i\chi$, $|\chi|<1$. Use $e^{-i\omega t+im\phi}$ with the future-horizon static prescription. Each input below denotes a monic **solid** harmonic. The coefficients refer to the component of the nonlinear field proportional to the specified product of amplitudes.

| Applied fields | Observed electric mode | Nonzero positive zero of the response |
|---|---|---|
| Three Maxwell $(3,1)$ fields | Maxwell $(3,3)$ | $\sqrt{2(25+\sqrt{328441})/4553}=0.512568894366387\ldots$ |
| Two gravitational $(2,2)$ fields and one gravitational $(6,2)$ field | Gravitational $(6,6)$ | $\sqrt{8841/731621}=0.109927819609086\ldots$ |

**What changes sign.** The primary result is the coefficient $\beta/i$ of the independent decaying logarithm in phase quadrature with the incident product. It is read after subtracting the complete retarded wave for every running applied harmonic. It changes sign at the indicated spin. The specified real resonant connection contribution has the same nontrivial zero. The growing coefficient of the corresponding Cartesian solid harmonic keeps its sign in both experiments. These calculations do not locate a zero of a total finite Wilson coefficient, an outgoing waveform or the entire perturbed field.

See [Conventions and interpretation](BASIS.md) for the input corrections, the measured output conversion, and the finite prescription.

## Reproduce

From this directory run the fast verification with Python 3.10 or newer. It needs only the standard library and the supplied data.

~~~sh
python -B verify.py
~~~

To generate both data files again, keep the sibling [cubic](../cubic/README.md) and [low_modes](../low_modes/README.md) directories in place. The field solvers use exact rational arithmetic with one FLINT thread. No network access or external repository is needed once the Python dependency is installed.

~~~sh
python -m pip install -r ../cubic/requirements.txt
python -B verify.py --full
~~~

The full run generates new field tables in temporary storage. It compares their exact contents with the supplied tables. The electromagnetic and gravitational calculations run sequentially in separate interpreters.

The [static references](data/static.json) are evaluations of Alan Zhang's earlier [RN four-leg program](https://github.com/Ailun-Zhang/cubic-love-numbers/tree/main/away_from_extremality/route_a), with the normalization of [S27–S30](https://arxiv.org/html/2612.01349v1). These earlier coefficients are inputs to the comparison at zero spin. To reproduce them separately, provide the path to a trusted copy of that program with its SymPy dependency installed.

~~~sh
python -B verify.py --prior /path/to/cubic-love-numbers/away_from_extremality/route_a
~~~

## What the checks use

* [maxwell_modes.py](maxwell_modes.py) gives the two stationary Maxwell helicities in ingoing coordinates. [electromagnetic.py](electromagnetic.py) forms the full quadratic Maxwell stress, solves the Einstein equations and includes both inverse metrics and the volume element in the cubic Maxwell density. A separate radial calculation solves the four-dimensional field equations directly, measuring each running wave before subtracting it.
* [gravity.py](gravity.py) removes the lower applied harmonics of the degree-six wave, solves both quadratic Einstein systems and compares the cubic curvature source with a direct metric solution. The amplitudes for subtraction are measured by that solution.
* [verify.py](verify.py) computes the adjoint projections and separately solves the Laurent-plus-log recurrence. It checks the static normalization, all measured coefficient polynomials, the two basis changes and 30 independently varied lower homogeneous modes.

In [electromagnetic.json](data/electromagnetic.json) and [gravity.json](data/gravity.json) the radial arrays are indexed by the power of $u$. Each row maps powers of the ingoing radius to exact rational coefficients. A single amplitude dictionary instead maps powers of $u$ to coefficients. Missing powers are zero. Higher gravitational source rows are retained only through their growing indicial power. The full radial interval between indicial powers is retained for both response channels.
