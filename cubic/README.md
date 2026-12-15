# Cubic tides in Kerr–Newman

**Alan Zhang**

Two copies of an electric-type $(2,2)$ tide and one $(4,2)$ tide drive a $(6,6)$ multipole. Both applied fields may have independent gravitational and Maxwell components. This directory tests the coefficient of the decaying logarithm after subtraction of the entire running, horizon-regular applied wave.

Let $b=\sqrt{M^2-Q^2}$, $x=a/b$, and let $\mathbf k_0$ be the static Reissner–Nordström decay vector for the same mass, charge and applied moments. With $e^{-i\omega t+im\phi}$, $a=J/M$ and $M^2>Q^2+a^2$, the result is

$$
 \boldsymbol\beta=12i x
 \prod_{j=1}^{5}\left[1+\left(\frac{36}{j^2}-1\right)x^2\right]\mathbf k_0 .
$$

The two components are measured in the gravitational and electrostatic potential basis. For purely electromagnetic incidence, the gravitational and electric entries of $\boldsymbol\beta/i$ reverse sign at different absolute charge ratios, $0.317333460880$ and $0.377660445341$. These are zeros of a response slope. They do not imply a zero of the entire field or of a finite conservative interaction. See [Derivation and conventions](DERIVATION.md) for the definitions, the two Green identities and the coverage of the calculation.

## Reproduce the result

Run the following commands from this directory, using Python 3.10 or newer without optimization. The archived-data check needs only the standard library.

~~~sh
python -B verify.py
~~~

This checks both Green projections of 82 sources, a separate rational recurrence, the applied coefficients in eight low-deficit controls, both response polynomials in all eight charged cases and the two sign reversals. For the 164 projections alone, run [green2246.py](calculation/green2246.py) with Python. The projection uses only the source entries of the tables.

To regenerate the fields in an empty temporary directory, install the one extra dependency into a Python environment of your choice. The tested configuration was Python 3.12 and python-flint 0.9.0.

~~~sh
python -m pip install -r requirements.txt
python -B verify.py --full
~~~

The full run uses one FLINT thread. It solves the field equations, requires both earlier tensor logarithms to vanish, subtracts the complete retarded wave and compares the six regenerated tables with their archived rational entries. The source and charged checks can also run separately with `--sources` or `--charged`. Both commands leave the supplied data untouched. [negative_charge.py](calculation/negative_charge.py) runs only the independent $Q/M=-8/17$ field calculation.

## Static input and attribution

The six static contractions in [static.json](data/static.json) are evaluations of the earlier [RN route A vertex by Alan Zhang](https://github.com/Ailun-Zhang/cubic-love-numbers/tree/main/away_from_extremality/route_a). The [RN supplement, S27–S30](https://arxiv.org/html/2612.01349v1) fixes their normalization and charge conversion. The pure-gravity entry belongs to the family in [Parra-Martinez and Podo, Eq. (E30)](https://arxiv.org/html/2612.04246v1). The linear absorptive factors follow [Chakraborty et al., Eqs. (10)–(12)](https://arxiv.org/abs/2610.17179). The calculation here tests whether the rotating nonlinear sources add an independent logarithmic residue.

The static inputs are supplied so that neither check above needs the earlier repository. To recompute them separately, use a trusted checkout of [the previous code](https://github.com/Ailun-Zhang/cubic-love-numbers), with its SymPy dependency, and pass the path to its `route_a` directory. The comparison used revision `ad7c345ea5f4449b46a789831ec606a89c87e690`.

~~~sh
python -B verify.py --prior /path/to/cubic-love-numbers/away_from_extremality/route_a
~~~

## Code and data

| Calculation | Files |
|---|---|
| Neutral Einstein–Maxwell source and two curvature projections | [Field equations](calculation/fields.py), [curvature](calculation/curvature.py), [neutral calculation](calculation/neutral.py), [six source arrays](data/channels_u15.json) |
| Freedom in lower homogeneous waves | [Generator](calculation/freedom.py), [48 decaying](data/decaying.json), [16 growing](data/growing.json), [12 lower incident projections](data/leak_u14.json) |
| Two independent radial checks | [Green projections](calculation/green2246.py), [direct logarithmic recurrence](calculation/recurrence.py) |
| Physical charged calculation | [Linear dictionary](calculation/charging.py), [coupled equations](calculation/physical.py), [field tests](calculation/charged_cases.py), [charged data](data/charged.json) |
| Tests for logarithms before the $66$ applied wave | [Upper-mode calculation](calculation/upper2246.py), [eight controls](data/upper.json) |

In a neutral radial array the list index is the power of $u=ia$ in unit seed mass. Each row maps radial exponents to exact coefficients. The primary table also contains a Laurent particular solution and the regular polynomial for the direct recurrence check. The charged data give $M,Q,b$, two input vectors, the measured growing coefficients and two dense lists for powers $u^0,\ldots,u^{15}$. Rational strings are exact. Both powers of the repeated input are already included in the reported coefficient.
