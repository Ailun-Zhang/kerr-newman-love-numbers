# Charged octupoles under exchange of the measured leg

For three equal real applied mass and electric columns $v=(g,v_e)$ on the solid $31$ mode and a freely chosen $3,-3$ column $w=(h,k)$, let $\mathbf b_{\rm dir}$ be the raw cubic decay log at $33$. Let $\mathbf b_\times$ be the raw $3,-1$ decay log from two $v$ inputs and one $w$ input, in the physical mass-center convention below. Both use the coefficient of the monomial, before multiplying by factorials. The directly checked relation is
$$
 \boxed{\displaystyle
 g b_{\times,g}-v_e b_{\times,e}
 =-15\,(h b_{{\rm dir},g}-k b_{{\rm dir},e}).}
$$
The common minus sign and the 15 follow from the signed physical pairing, the three equal incident slots, $2!$ versus $3!$, and $\mu_{33}/\mu_{31}=15$. In particular a pure $V31$ source has $b_{\times,e}=+15 b_{{\rm dir},g}$ for a unit mass test and $b_{\times,e}=-15 b_{{\rm dir},e}$ for a unit electric test.

The proof below uses a supported, stationary, polarized near-zone coefficient. All proper two-leg sums have $|m|=2$. The final crossed output has $m=-1$. This sector needs its gravitational dipole condition even when the physical incident column is purely electric and the hole is charged.

## The low gravitational constraint

Work first on the neutral seed, in units $b=\sqrt{M^2-Q^2}=1$, $u=ia$. At order three and fixed Fourier weight the equations for the unknown are the linearized equations about the seed, with known lower-field sources. At a radial power $p$ use the [flat orbit Ricci equations](../../flow/HIERARCHY.md). On the $\ell=1$ harmonic fix the polar radial-angular component to zero. Set the angular trace of the **new metric** and its axial radial-angular part to zero as a gauge choice. The radial metric coefficient is twice the polar mixed coefficient of the required Ricci tensor. No inverse of $\ell(\ell+1)-2$ is taken.

For clarity, suppose the residual Ricci rows on that harmonic are $a_0 x^{p-2}Y$, $c_0 x^{p-1}X_A$ and $d_0 x^p q_{AB}Y$ with $X_A$ axial and $q_{AB}$ the round angular metric. The polar mixed row has been solved. With $P=p+\partial_{\log x}$, the angular and radial Bianchi equations for the trace-reversed residual give
$$
 a_0=0,\qquad (P+1)c_0=0,\qquad P d_0=0 .
$$
Thus the only possible obstructions are a constant trace at $p=0$ and an axial curl at $p=-1$. Every input in the present physical family has odd spatial parity, including the compensating electric dipole. A triple has odd parity and the axial $\ell=1$ vector has even parity. The axial obstruction vanishes. The calculation checks it directly.

For the polar condition a free growing real dipole $F xY$ in both gravitational Ernst components changes the order-zero angular trace residual by $-12F$. Indeed the seed monopole $1/x$ supplies $-4F Y$ in the scaled radial Ricci source and $-2F D_A Y$ in its mixed source. The resulting radial metric entry $-4F$ contributes $-12F$ to the angular trace, whose direct source from the monopole is zero. Choose $F$ to cancel the trace residual, then repeat that grade. This is the polar support condition. The independent solver [joint.py](joint.py) verifies **all** rows at every retained grade. A regular Maxwell dipole can also cancel any additional physical electric dipole in this ordinary supported completion. That change is a homogeneous linear wave at this order and carries no log.

A change of the origin in the remaining polar decay can leave a gauge log in coordinate components. We read the two normalized radiative projections, which annihilate that displacement. The optional control compares this prescription with the [alternative dipole gauge](../../flow/series/balance.py). The signed moment test below also eliminates any arbitrary initial seed mass dipole. These steps concern the specified log and the associated finite connection. They supply no energy balance for an external support mechanism.

## Input and center calibration

Let $c=M/b$, $\sigma=Q/b$, $q=\sigma/c$, and $\mathsf B=\left(\begin{smallmatrix}c&\sigma\\\sigma&c\end{smallmatrix}\right)$. Write $a$ in seed units throughout this section. The inverse boost gives the two incident octupoles
$$
 A=c(g-qv_e),\qquad B=c(v_e-qg).
$$
The physical $31$ mode in the neutral gravitational sector uses the separated $G31+(16a/15)B21$, with the physical magnetic polarization. Its solid potential contains the compensating mass dipole $4a^2 A/5$. The unit [electric solid](../MAXWELL31.md) uses $V31+(8a/15)W21-(8a^2/25)V11$. In addition, prescribe a **separate** seed electric dipole
$$
 D=-\frac45 q a^2 A .
$$
Indeed $\mathsf B(4a^2 A/5,D)^T=(4a^2(g-qv_e)/5,0)^T$. The physical electric dipole is zero. The remaining physical mass dipole in the applied field supplies the required acceleration. This fixes which incident field is varied in the experiment.

Let $g_3,e_3$ be the crossed solid decays at the seed mass center and $e_1$ its independent electric dipole. With the Fourier weight $-1$ understood, their conversion from separated amplitudes is
$$
 g_3=d^g_3+\frac{10a}{3}d^B_2,\qquad
 e_3=d^e_3+\frac{5a}{3}d^W_2-3a^2 d^e_1,\qquad e_1=d^e_1.
$$
The angular weights $\mu_{31}=16/75$, $\mu_{21}=2/3$, $\mu_{11}=2$ give precisely these two octupole combinations. [center.wl](center.wl) checks them independently by expanding the full chiral potentials in flat oblate coordinates, on both signs of $m$. These transitions change the angular degree by exactly the radial deficit. The angular bound therefore rules out mass factors in the conversion coefficients.

The additional $D$ in the incidence is essential in the decay test. The seed contraction divided by $\mu_{31}$ is
$$
 A g_3-B e_3-\frac{75}{8}D e_1 .
$$
There is a direct geometric explanation. Translate the isolated monopole and spin quadrupole $1/R-a^2 P_2(n_z)/R^3$ by a transverse displacement. The first variation $-\delta\mathbf x\cdot\nabla$ of the quadrupole produces a $31$ coefficient $-15a^2/2$ times the newly introduced $11$ coefficient. The electric background has the same ratio. If the seed has an arbitrary origin with mass dipole $g_1$, first boost the raw pair $(g_3-15a^2 g_1/2,e_3)$ and then add $(15a^2/2)(1,q)(c g_1+\sigma e_1)$ to return to the physical mass center. The result is independent of $g_1$,
$$
 \mathbf b_\times=\mathsf B\binom{g_3}{e_3}
       +\frac{15a^2}{2}\,\sigma e_1\binom{1}{q},\qquad
 g b_{\times,g}-v_e b_{\times,e}
 =A g_3-B e_3-\frac{75}{8}D e_1 .
$$
The angular normalization, translation and signed contraction have separate checks. The nonzero displacement of the boosted mass center is what a test omitting the last term misses.

## Independent polynomial test and interpretation

The twelve crossed triples are formed from two members of $\{A,B,D\}$ and either sectoral seed test. [joint.py](joint.py) solves these triples with independent labels, projects the complete first log in both radial signs and chiralities, subtracts the regular applied waves, and reads the independent decays through radial grade 13. Those numbers are compared to the [ten direct monomials](../../flow/octupole/ten.json) with independent $A,B,D$ and both sectoral test coefficients. Only afterwards is the charged, zero-applied-electric-dipole relation imposed. The checks require no fit in charge, spin or the incident mass-to-electric ratio. The copied coefficient convention of the series code has an extra factor of $i$ in a magnetic amplitude.

At any common zero of the [direct two-component response](../../flow/octupole/octupole.py), the scalar on the left of the boxed relation vanishes for **every** $w$. All three crossed incident slots are equal. The common in-phase factor at output $-1$ then makes the paired in-phase derivative vanish as well. For a nonzero direct coefficient,
$$
 C_1^\parallel=C_2^\parallel=C_3^\parallel
 =\frac{\coth x_1}{3\coth(3x_1)}C_4^\parallel,\qquad x_1=\pi a/d.
$$
Equal degree gives identical distance and ray weights. At a common zero the identity controls a **contraction** of the crossed vector. The orthogonal response and the finite quadrature are not constrained to vanish. For example near $Q/M=0.20849765533$, $a/M=0.63265490319$, pure $V31$ incidence gives raw electric crossed logs before the center correction of approximately $0.01179555i$ and $-0.01071492i$ in $M=1$ units for the mass and electric tests. The correction cancels each at the common zero. The centered crossed mass readings are about $-0.22808484i$ and $0.27941883i$.

From the repository root run

~~~sh
python -B work/loading/joint.py --controls
~~~

Omit **--controls** to skip the alternative origin treatment and four extra homogeneous pair waves. For the independent physical dictionary in the Wolfram Language evaluate

~~~wolfram
Get[FileNameJoin[{Directory[], "work", "loading", "center.wl"}]]
~~~

The returned **Passed** entry should be **True**. The direct calibration and the two finite loading prescriptions are described in [the adjacent note](README.md).
