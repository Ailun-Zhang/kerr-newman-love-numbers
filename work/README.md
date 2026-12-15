# Stationary work and spin balance

The [finite work calculation](WORK.md) gives the symmetric fourth derivative of the in-phase response integrated along a straight loading path. For signed weights $(m,m,m,-3m)$ its ratio to the fourth-leg response is $(1+T^2)/(1+3T^2)$ with $T=\tanh(\pi ma/d)$. The result requires the four directions to be admissible and the moment and source to use the same physical pairing. This applies to the charged high-weight family $(2,2,2,-6)$.

The [Maxwell octupole example](MAXWELL31.md) admits a crossed $|m|=1$ output on neutral Kerr. Its in-phase coefficient changes sign at $|\chi|=0.5125688943663868614\ldots$. The quadrature of the crossed sum remains nonzero there. [Spin and area balance](TORQUE.md) shows that the real tide continues to dissipate. These statements distinguish the specified connection and its circulation from the choice of a local conservative counterterm.

## Reproduction

Use Python 3.12 with python-flint 0.9.0. From the repository root run

~~~sh
python -B work/check.py
~~~

The script uses one FLINT thread. It imports [the stationary quotient equations](../flow/series/electro.py) and their neighboring series modules. No files or tables are generated. The final line should be **PASS Maxwell 31 and 33 growth, complete future subtraction and crossed sum**.

Three independent labels retain all mixed derivatives. The first-order inputs are the complete physical electric solids. The second-order gravitational fields have $|m|=2$ in either experiment. At order three the Maxwell source is solved in the neutral quotient and the gravity residual is required to vanish before every scalar inversion. The highest radial degree is nine. Keeping thirteen inverse-radius corrections reaches the independent $r^{-4}$ decay of the octupole. The code projects the first logarithm on both radial signs and both chiralities, subtracts the complete regular linear field, and reads the decay from the remainder. For the direct $+3$ output and the three crossed $-1$ harmonics it tests every power above the decay, its coefficient and the full paired sum. Coefficients are exact polynomials in $u=ia$ at $M=1$.

For the independent algebraic and high-precision checks use the Wolfram Language, also from the repository root.

~~~wolfram
Get[FileNameJoin[{Directory[], "work", "verify.wl"}]]
~~~

The returned association should have **Passed** equal to **True** and all four component tests true. It also gives the positive spin zero and its nonzero quadrature. Each file can be evaluated by itself for the detailed residuals.

| File | Check |
| --- | --- |
| [solid31.wl](solid31.wl) | Both signs of the applied Maxwell octupole, its two compensating lower waves and the independent Cartesian decay conversion |
| [work.wl](work.wl) | Symmetric derivative, circulation, common-scale cancellation, charge pairing and explicit contact integrals |
| [ray31.wl](ray31.wl) | Direct and crossed growth polynomials, the exact zero, nonzero quadrature, two digamma evaluations and a numerical derivative of the Gamma ratio |
| [torque.wl](torque.wl) | Signed real-pair flux, general quadrupole and uniform-field limits, charge boost, area balance and both solid octupole spin rates |

The derivations use $G=c=1$ and a subextremal background. The radial subtraction is specified in [the work note](WORK.md). The checks recover the indicated polarized coefficients. They do not construct a global time-dependent loading apparatus or an independent thermodynamic ensemble.
