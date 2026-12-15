# Kerr octupole probes with an $m=1$ incident wave

**Alan Zhang**

This calculation extends the [cubic transfer tests](../cubic/README.md) to vacuum Kerr data with a constrained dipole. The $(2,2),(2,2),(3,1)\to(5,5)$ channel gives the cleanest result. It requires a compensating acceleration but no first-order spin-axis rotation. The $(2,1),(2,1),(3,1)\to(3,3)$ result refers to axes following the spin.

Let $\chi=a/M$, $|\chi|<1$, and use $e^{-i\omega t+im\phi}$ with the future-regular static limit. Write $\beta$ for the independent coefficient of the decaying logarithm after the entire running applied wave has been removed. In the monic basis of [Conventions and checks](BASIS.md), the two ratios are

$$
 \begin{aligned}
 \frac{\beta_{55}}{k^{(0)}_{55}}
   &=10 i\chi\prod_{j=1}^{4}\left[1+\left(25/j^2-1\right)\chi^2\right],\\
 \frac{\beta_{33}}{k^{(0)}_{33}}
   &=6 i\chi\left(1-\frac34\chi^2\right)
       (1+8\chi^2)\left(1+\frac54\chi^2\right).
 \end{aligned}
$$

The separated $53$ logarithm vanishes for the second drive. A projection of the subleading field onto a degree-five scalar harmonic can nevertheless be nonzero. [BASIS.md](BASIS.md) gives that conversion and the residual angular gauge check. Neither ratio is a finite conservative Love number.

## Reproduction

Run from this directory with Python 3.10 or newer, without optimization. The fast check needs only the standard library.

~~~sh
python -B verify.py
~~~

The full calculation uses the unchanged [cubic field modules](../cubic/calculation/) and their single extra dependency. It writes fresh data in a temporary directory and compares the exact entries.

~~~sh
python -m pip install -r ../cubic/requirements.txt
python -B verify.py --full
~~~

The three [static coefficients](data/static.json) come from the earlier [RN route A program](https://github.com/Ailun-Zhang/cubic-love-numbers/tree/main/away_from_extremality/route_a), using the normalization in [Zhang, S27–S31](https://arxiv.org/html/2612.01349v1). The nonrotating $33$ example also occurs in [Parra-Martinez and Podo, Eqs. (14)–(19)](https://arxiv.org/html/2612.04246v1). To recompute these inputs, pass a trusted checkout of the earlier program with its SymPy dependency installed.

~~~sh
python -B verify.py --prior /path/to/cubic-love-numbers/away_from_extremality/route_a
~~~

## Data

* [modes.json](data/modes.json) stores the projected pair and cubic sources with and without the magnetic correction to the $31$ wave. The corrected cases include the applied and remaining log tensors projected onto scalar moments. In each record **mp** is the azimuth of the repeated quadrupole. The cubic outputs are keyed by degree. Their azimuth is $2m_p+1$.
* [additions.json](data/additions.json) records freely normalized lower growing and decaying waves. Each row identifies the remaining linear wave, the intermediate mode, its boundary branch and the output sources. An empty source lies below the radial range of both possible resonances.
* [generate.py](generate.py) reconstructs the incident Hertz waves, solves the full lower equations, forms both helicity sources and makes a separate metric readout. [verify.py](verify.py) uses rational arithmetic and checks two Green projections plus a direct far recurrence on each of 46 pair, 16 cubic and 110 lower-mode source arrays. No numerical fitting is involved.

The source lists are indexed by the power of $u=i\chi$, with radial powers as dictionary keys. The metric dictionaries instead use the powers of $u$ as their keys. Missing coefficients are zero.
