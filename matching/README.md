# Finite Kerr response in a curvature-ring experiment

This package treats a neutral Kerr hole, a weak aligned electric quadrupole, and one electric probe with azimuth m=2. It keeps the first power of each drive and terms through spin squared. No real stationary configuration at second order in the probe itself is assumed.

The principal finite output is a coefficient of a **specified geometrical measurement**. Let $R$ be the equilibrium curvature radius defined below, $y=M/R$, $\chi=a/M$, $H=\ln(R/2M)$, $s=M^2g_0$, and $w=M\omega$. Normalize the complex equatorial quadrupole readout by the applied probe and call its half squared modulus $I$. With both derivatives taken at zero drive and frequency,

$$
 \boxed{[y^5]\,(\partial_s+4\chi\,\partial_w) I
   =-\frac{5224}{135}\chi^2+O(\chi^4).}
$$

The derivative is along the direction of zero change in calibrated horizon detuning. The radial logarithm cancels there. The finite coefficient survives. It includes the lower-order fields and the nonlinear readout. This is not an intrinsic Love number. A different, equally measurable normalization gives $+16\chi^2/135$ at the same power. Both results have the same response to a unit local quadrupole insertion. The difference is determined by the lower-order transfer.

[Ring calculation](RING.md) gives the measurement, gauge tests, clock and charge conventions, and comparison with the exact radial solution. [Worldline matching](MATCHING.md) exhibits two finite-part prescriptions at fixed subtraction length and unchanged exterior. It states what the calculation can and cannot say about a Wilson coefficient.

## Reproduction

Python 3.12 was used for testing. The quick check needs SymPy. Full regeneration also needs python-flint. Dependency versions used are in [requirements.txt](requirements.txt).

    python -B verify.py
    python -B reproduce.py

The first command reads the committed exact radial functions in [data/ring_fields.json](data/ring_fields.json). It checks the complete static-frequency-compensated identity, both real readouts, the shell projection, the two profile normalizations and a transverse-traceless three-leg normalization. It normally takes seconds.

The second command solves all field equations afresh in the bundled code and compares the result to those functions. It checks changes of homogeneous data in both frames, an independent purely helical solution, 18 full curvature and gauge tests, projection against [data/closed_02.json](data/closed_02.json), an independently normalized Schwarzschild decayer, and all metric components in six UV schemes. It uses one arithmetic thread and took about a minute on the development system. Both checks run offline in a standalone copy of the repository. Run with assertions enabled.

The two files [solver/action_profile.wl](solver/action_profile.wl) and [solver/profile.wl](solver/profile.wl) are optional independent Wolfram Language checks. Load them with Get in any local Wolfram Language session.

## Details of the code and archived inputs

* The Einstein recursion in [solver/ef.py](solver/ef.py), [solver/solve.py](solver/solve.py) and [solver/extended.py](solver/extended.py) uses a horizon-regular ingoing gauge. Its source is the general stationary EF solver restricted to these drives. [solver/ring_field.py](solver/ring_field.py) evaluates the geometrical scalar. [solver/certificate.py](solver/certificate.py) compares the two prescriptions and tests homogeneous solutions.
* [solver/full_curvature.py](solver/full_curvature.py) works from the metric only, recomputing the inverse and a full four-dimensional curvature contraction. [solver/frequency_ring.py](solver/frequency_ring.py) generates the independent frequency derivative by a helical coordinate driver.
* [solver/closed_bridge.py](solver/closed_bridge.py) checks the spin expansion of the closed radial solution with the nonlinear gauge transformation. The archived pairwise rational and atanh coefficients are the axisymmetric-anchor plus m=2 entry of the independent Kerr radial calculation. They are used only for comparison. The ring readout is generated from the full metric, including higher harmonics and lower-field products.
* [solver/blmap.py](solver/blmap.py) and [solver/bl_verify.py](solver/bl_verify.py) implement the transfer to Boyer-Lindquist angular gauge. [solver/point_match.py](solver/point_match.py) solves an independent exterior recurrence from lower data. It checks every component down to the resonant power through spin squared against each finite matching prescription.

The radial functions use dimensionless $r=R/M$ after the perturbative fixed-ring displacement. In the solver, $B=ia/M$, and the two auxiliary source amplitudes are $p=-3M^2g_0/2$ and $q=-M^2g_2/2$. The symbol q in these files is a probe amplitude. No electromagnetic charge is present. The frequency driver uses $p=iM\omega/2$ instead. The data contain $H=\ln(r/2)$ and $P=\operatorname{Li}_2(1-r/2)$. The expansion is taken in the weak-field annulus and has no uniform horizon or extremal interpretation.
