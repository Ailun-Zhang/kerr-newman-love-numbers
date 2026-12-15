# A conditional 8PN separation in a Kepler experiment

This note computes the first conservative variation with respect to a specified set of local interactions. The masses, physical spins, all other couplings, exterior contributions and radiative dynamics are held fixed. A finite reallocation between a contact and its exterior counterpart leaves all total observables invariant. Here the coefficients represent **actual changes in the fixed action**, whose orbital effects one wants to distinguish. The construction does not identify the black-hole value of an isolated worldline coefficient.

## Model and power counting

Use \(G=c=1\), response mass \(M\), companion mass \(m>0\), total \(T=M+m\) and \(\lambda=T/m\). The spin unit vector is \(s\), and \(\chi\) is the dimensionless spin. Write the relative separation and velocity from the responding body to the companion as
\[
 {\bf r}=r n,\qquad {\bf v}=r(u n+h t),\qquad
 u=\dot r/r,\qquad h=\dot f .
\]
Here \(t\) is the unit direction of increasing true anomaly \(f\), and \(k=n\times t\). The Kepler equations are
\[
 \epsilon=m/r^3,\quad \dot\epsilon=-3u\epsilon,\quad
 \dot u=h^2-u^2-\lambda\epsilon,\qquad\dot h=-2uh .
\]
The real orbit has \(r>0\). Set \(A=s\cdot n,\ B=s\cdot t,\ \sigma=A^2+B^2\).
At leading order \(s\) and \(k\) are fixed, so \(\dot A=hB\) and \(\dot B=-hA\).

Define \(R_v\) as the infinitesimal rotation acting on every STF index, with \((v\times)\) the usual right-handed cross product. We use the positive Newtonian potential and the magnetic sign in the following equations
\[
 \begin{aligned}
 E_{ij}&=\epsilon(3n_i n_j-\delta_{ij}),&
 E_{ijk}&=\frac{3\epsilon}{r}(5n_i n_j n_k-3n_{(i}\delta_{jk)}),\\
 B_{ij}&=(R_{\bf v}E)_{ij},&
 B_{ijk}&=\frac{2}{3}(R_{\bf v} E_3)_{ijk}.
 \end{aligned}
\]
The electric moments are derivatives at the responding body, and \(E_3\) denotes the rank-three tensor here. The leading magnetic quadrupole is the velocity boost of the electric curvature in this sign convention. Its STF spatial derivative acts first on the electric field, holding the source velocity fixed. Symmetrizing the two rotated indices over the three slots gives \(2/3\). Reversing the magnetic convention changes both mixed coefficients' signs.

Consider the local variation
\[
 \frac{\delta L}{M^7\chi^2} =
 C_F F+C_G G+U H_0+V H_s+P H_A+Q H_B ,
\]
with
\[
 \begin{aligned}
 F&=\mathrm{tr}(E^3)-\tfrac12(sEs)\mathrm{tr}(E^2),&
 G&=\mathrm{tr}(E^3)+\tfrac32(sEs)\mathrm{tr}(E^2),\\
 H_0&=\mathrm{tr}(\dot E^2),&
 H_s&=s\cdot\dot E^2s,\\
 H_A&=(R_s\dot E)_{ij}B_{ijk}s_k,&
 H_B&=(R_s\dot B)_{ij}E_{ijk}s_k.
 \end{aligned}
\]
The six dimensionless coefficients are arbitrary variations. Every displayed operator scales as length to the power \(-6\). On a Kepler orbit \(h^2\sim u^2\sim T/r^3\), so each term is of order \(r^{-9}\), eight powers beyond the Newtonian potential. Time derivatives may be taken in inertial axes at this order. Post-Newtonian corrections to these *insertions*, including spin transport, enter at higher order. Lower-order interactions can have their own order-\(r^{-9}\) dressings. The companion note [CIRCULAR.md](CIRCULAR.md) treats the spin-linear derivative coupling separately.

The displayed basis is a useful comparison space. It includes both parity-even contractions quadratic in spin and \(\dot E\), and the two harmonically allowed time-derivative cross-terms between electric and magnetic multipoles of ranks two and three. In particular \(2\otimes3\) contains one spin-two representation. Couplings to other tidal observables, static higher-rank moments, derivatives already fixed by an independent two-point match, and any relations between the displayed coefficients must be handled separately before applying a result to a particular body.

For a periodic Kepler solution consider \(\delta{\cal W}=\int\delta L\,dt\) over one radial period. Equivalently \(-\delta{\cal W}\) divided by the period is the orbit average of the first Hamiltonian variation at fixed Kepler actions and pericentre orientation. This follows by differentiating the Legendre transform at fixed canonical momenta. It also follows by varying the action on the unperturbed orbit. For the degenerate Kepler problem we retain the secular Hamiltonian as a function of its slow angles, before averaging over any pericentre orientation. Local first-order field or coordinate changes proportional to the Kepler equations and single-valued total derivatives do not affect this integral. The corresponding integral along a scattering orbit is unchanged if the boundary term vanishes on each asymptote. These statements concern a conservative orbital experiment. The radiated multipoles are separate observables.

## An exact degeneracy

The moving basis gives \(\dot E=-3uE+hR_k E\) and \(\dot B=-4uB+hR_k B\). Direct contraction yields
\[
 \begin{aligned}
 F/\epsilon^3&=9(1-A^2),&G/\epsilon^3&=3(9A^2-1),\\
 H_0/\epsilon^2&=18(3u^2+h^2),&
 H_s/\epsilon^2&=9[(1+3A^2)u^2-2ABuh+\sigma h^2],\\
 H_A/\epsilon^2&=(60-108A^2-72B^2)h^2-144ABuh,\\
 H_B/\epsilon^2&=(-18+18A^2+36B^2)h^2+288ABuh .
 \end{aligned}
\]
For an equatorial orbit \(A=B=0\), one already finds
\[
 \boxed{H_0-20H_s=18\lambda\epsilon^3+
 18\frac{d}{dt}(\epsilon^2u).}
\]
Thus even eccentricity and a range of impact parameters do not distinguish \(9C_F-3C_G\) from two independent frequency-squared coefficients in this geometry at a fixed mass ratio.

For arbitrary orientation the stronger identity is
\[
 \boxed{\frac{3\lambda}{2}(G-F)-\frac{14}{3}H_0+14H_s+2H_A+H_B
 =18\frac{d}{dt}\big\{\epsilon^2[u(1-3A^2)+hAB]\big\}.}
\]
For example the first derivative on the right contributes
\(\epsilon^2[(1-3A^2)(h^2-7u^2-\lambda\epsilon)-6ABuh]\)
before multiplication by 18. The second contributes
\(\epsilon^2[(B^2-A^2)h^2-8ABuh]\).
The boundary term vanishes over every regular closed orbit and at either end of a Kepler scattering trajectory. Hence at a fixed mass ratio the conservative first-order action cannot distinguish the coefficient shift
\[
 (\delta C_F,\delta C_G,\delta U,\delta V,\delta P,\delta Q)
 \propto(-3\lambda/2,3\lambda/2,-14/3,14,2,1).
\]
Its explicit dependence on the companion prevents interpreting this as a universal redundancy of single-body Wilson coefficients.

## Rank and recovery

On an ellipse let \(p>0\) be the semilatus rectum and \(0\le e<1\) the orbital eccentricity. Use
\[
 w_f=1+e\cos f,\qquad r=p/w_f,\qquad
 h=\sqrt{T/p^3}\,w_f^2,\qquad
 u=\sqrt{T/p^3}\,e\sin f\,w_f,\qquad dt=df/h .
\]
Divide \(\delta{\cal W}\) by \(2\pi M^7\chi^2m^3/(\sqrt{T}p^{15/2})\) and take the coefficients \(e^0\) with spin along \(k,x\), followed by \(e^2\) with spin along \(k,x,y\). Here \(x\) points to pericentre and \(y=k\times x\). At zero eccentricity the in-plane angle is immaterial. With column order \((C_F,C_G,\lambda U,\lambda V,\lambda P,\lambda Q)\), the five rows are
\[
 \begin{pmatrix}
 9&-3&18&0&60&-18\\
 9/2&21/2&18&9&-30&9\\
 189/2&-63/2&279&9/2&840&-252\\
 189/8&1449/8&279&1197/8&-420&-189\\
 567/8&315/8&279&999/8&-420&441
 \end{pmatrix}.
\]
For instance the weights before azimuthal averaging are \(w_f^7\) for \(\epsilon^3\) and \(e^2\sin^2 f\,w_f^6\) for \(\lambda^{-1}\epsilon^2u^2\). The first five columns have determinant \(-137781000\). Combining this lower bound with the total derivative proves the rank is exactly five for the displayed space. Appending the equatorial circular row at a different \(\lambda'\), using unscaled columns throughout, gives determinant
\(-2480058000\,\lambda^3(\lambda'-\lambda)\).
Thus this particular degeneracy can be lifted in a two-mass-ratio comparison of the same responding object. In a real binary both bodies can deform. The comparison would need their responses to be known separately.

## A trace projection at one mass ratio

For the spin average, the three axes \(k,x,y\) with equal weight suffice. Average opposite orientations as well to remove spin-odd terms and extract the spin-squared coefficient at fixed spin-independent data. Use
\[
 J=\int\epsilon^3dt,\qquad K=\frac1{\lambda}\int\epsilon^2u^2dt,\qquad
 {\cal A}(e)=\frac{\langle\delta{\cal W}\rangle_s}{M^7\chi^2 J}.
\]
Since \(\langle s_i s_j\rangle=\delta_{ij}/3\), the two mixed terms vanish, \(H_s\) averages to \(H_0/3\), and both \(F,G\) average to \(6\epsilon^3\). The scalar identity for \(d(\epsilon^2u)/dt\) gives
\[
 {\cal A}=6(C_F+C_G)+18\lambda(U+V/3)(1+10K/J),\qquad
 \frac KJ=\frac{e^2}2+O(e^4).
\]
Consequently the combination
\[
 \boxed{(1-\tfrac15\partial_{e^2}){\cal A}\big|_{e=0}=6(C_F+C_G)}
\]
removes all four derivative terms in the comparison space. The same combination follows from any two values of \(K/J\) by fitting a straight line in \(1+10K/J\). This is a statement about amplitudes of independent changes in a specified local action. In particular a \(B_3:B_3\) contribution, if present and unknown, or the dressed spin-linear coupling can contaminate the measurement. Neither may be ignored in a full matching calculation.

## A reduced electric experiment

If the mixed coefficients \(P,Q\) are fixed independently, average the spin azimuth in the orbital plane at each chosen \(\sigma=\sin^2 i\). The expression for the first variation takes the form
\[
 \frac{\langle\delta{\cal W}\rangle_\psi}{M^7\chi^2}
 = J(A_0+\sigma A_i)+K(B_0+\sigma B_i).
\]
The four entries are
\[
 \begin{aligned}
 A_0&=9C_F-3C_G+18\lambda U, & A_i&=(27C_G-9C_F)/2+9\lambda V,\\
 B_0&=180\lambda U+9\lambda V, & B_i&=153\lambda V/2 .
 \end{aligned}
\]
The determinant is \(1487160\,\lambda^2\). With \(P_0=A_0-B_0/10+B_i/85\) and \(R_0=A_i-2B_i/17\), one obtains \(C_F=P_0/8+R_0/36\), \(C_G=P_0/24+R_0/12\). This inversion uses two inclinations and two distinct values of \(K/J\), including a circular and a noncircular case.

The [exact check](projectors.wl) constructs all six tensors, verifies both total derivatives and evaluates the determinant and projection identities using polynomial integrals. The [independent numerical check](conics.py) uses direct orbits, including scattering.

