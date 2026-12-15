# Direct angular primitive for the stationary cubic vertex

From this folder run **python direct.py** with Python 3.12 and python-flint 0.9.0. This checks 192 polynomial identities and 160 endpoint divisibilities. Its only inputs are the three raw density tables and [data/direct_coeffs.json](data/direct_coeffs.json). The [full reproduction command](../REPRODUCING.md) reconstructs that table from a separate angular integration by parts in a fresh directory. The proof below only uses the direct identities.

## Statement

Work on neutral Kerr in units of its mass, in the ingoing coordinates $(v,r,y,w)$ with $y=\cos\theta,\ w=i\tilde\phi$. Set
$$
 u=ia,\qquad S=1-y^2,\qquad \Delta=r^2-2r-u^2,\qquad
 \delta=u(y^2-1)-2y,\qquad D=\Delta(uy)=u\delta .
$$
The two probe legs have $m_1=m,\ m_2=-m$, possibly unequal degrees $\ell_1,\ell_2$, and $\lambda_i=\ell_i(\ell_i+1)$. Each gravity leg has $\ell\ge2$, each Maxwell leg has $\ell\ge1$. Let $H_i$ be a scalar associated Legendre harmonic, $J_i=SH_i'$. Let $P_i$ be the monic radial Maxwell polynomial on a Maxwell leg, or the **derivative** of the monic radial Hertz polynomial $U_i$ on a gravity leg. The different leading coefficients in these definitions are intentional. For either leg
$$
 \Delta P_i''+2um_iP_i'-\lambda_iP_i=0,\qquad
 (\lambda_i-2)U_i=\Delta P_i'+(2um_i-\Delta')P_i
 \quad\text{on gravity legs}.
$$
Use the column
$$
 V=(H_1,J_1)^T\otimes(H_2,J_2)^T
   \otimes(P_1,P_1')^T_{r=uy}\otimes(P_2,P_2')^T_{r=uy}
$$
in lexicographic order. The radial primes denote $d/dr$.

Let $\rho$ be the full local trilinear density including its volume factor, after removing the common azimuthal exponential. Define $\rho_e=[\rho(r,y)+\rho(r,-y)]/2$, reflecting the **entire** density. The identity is
$$
 \underset{r=uy}{\mathrm{Res}}\,\rho_e(r,y)
       =\frac{d}{dy}\frac{F^T V}{B}.
$$

| Vertex | Raw tables | $B$ | Maximum degree of $F$ in $y$ |
|---|---|---|---|
| Gravitational anchor with two gravity legs | gravity_electric_0, gravity_electric_1, gravity_magnetic_0, gravity_magnetic_1 | $S y^3 D^2$ | 15 |
| Gravitational anchor with two Maxwell legs | direct, direct_Eb | $\delta$ | 6 |
| Maxwell anchor with one gravity and one Maxwell leg | raw, nob, raw_Eb, nob_Eb, raw_Gb, nob_Gb | $\delta^2$ | 9 |

For gravity the last digit is $(\ell_1+\ell_2)\bmod 2$. On the first leg electric and magnetic mean the sum and difference of the two helicities. The second leg uses one helicity. Equatorial reflection interchanges the two test helicities, with the harmonic parity and the parity of the incident field. For a scalar harmonic it gives $H_i(-y)=(-1)^{\ell_i+|m|}H_i(y)$, with the opposite sign for $J_i$. For the Maxwell-containing vertices an **Eb** or **Gb** suffix changes a Maxwell or gravity leg to the helicity difference. The sectors of opposite total parity integrate to zero directly. **raw** uses the separated Maxwell quadrupole, **nob** includes its compensating magnetic dipole. For a double helicity difference on the two transverse legs, [crossed.py](crossed.py) regenerates the raw tensor in memory. It verifies that the positive-pole primitive is the negative of the matching **Eb** column. This gives 32 additional polynomial identities and 16 endpoint tests.

## Why the integral vanishes

For the polynomial legs the only finite radial poles are $r=\pm uy$. Their sum equals the coefficient of $r^{-1}$, with positive sign. Set $\mathscr A(y)=F^TV/B$. The reflected contribution at the other pole gives
$$
 [r^{-1}]\rho_e(r,y)
      =\frac{d}{dy}\{\mathscr A(y)-\mathscr A(-y)\}.
$$
For real nonzero spin, $\delta$ has no real zero in $[-1,1]$. At $y=0$ the original large-radius coefficient is analytic. The combined primitive is meromorphic there, so any negative Laurent power would produce a pole of its derivative. Its singularity is removable. This argument avoids choosing a contour at the coincident poles.

At the two angular boundaries $H_i,J_i=O(S^{|m|/2})$. The gravitational primitive is $O(S^{|m|-1})$ and both Maxwell primitives are $O(S^{|m|})$. In particular every endpoint term vanishes for the physical measurement $|m|\ge2$. This proves the integrated residue is zero. The result at $u=0$ follows by continuity of the original Laurent coefficient, before the partial fraction step.

For the remaining mathematical projections put $h=|m|,\ e=\pm1,\ H=S^{h/2}L$, $L(e)=1$. Then
$$
 L'(e)=\frac{\lambda-h(h+1)}{2e(h+1)},\qquad
 S^{-h/2}J=SL'-hyL .
$$
Write $q=1$ for gravity and $q=0$ for the other vertices. For $h\le q$, insert the Taylor polynomial of $L$ through degree $q-h$ in the angular factors. For each of the four independent radial products the numerator after removing $S^h$ is divisible by $(y-e)^{1+q-h}$. The test covers both signs of $m$ and both endpoints, retaining independent $\lambda_1,\lambda_2,u$. It does not supply a stationary solution in any constrained monopole or dipole sector.

## Direct coefficient check

Each entry in [data/direct_coeffs.json](data/direct_coeffs.json) lists 16 sparse polynomials. The variable order is $u,y,\lambda_1,\lambda_2,m$, called u,y,a,b,m in the code. The files store exponent vectors and rational coefficients as exact strings. For a raw term $r^d(r-uy)^{-n}(r+uy)^{-t}W(r)$, leave its angular factors outside and write $r=uy+z$. Its residue at $r=uy$ is
$$
 (uy)^d\sum_{q=0}^{n-1}
 \frac{[v^q]\,(1+2v)^d(1+v)^{-t}}{(2uy)^{t+q}}\,
 \frac{W^{(n-1-q)}(uy)}{(n-1-q)!}.
$$
The reflected term exchanges $n,t$ and includes the parity sign. Use the product rule on $W$, then reduce radial derivatives via the displayed ODEs. No derivative has been shifted under an integral.

For verification define
$$
 N_i=\begin{pmatrix}0&1\\m^2-\lambda_i S&0\end{pmatrix},
 \qquad M_i=\begin{pmatrix}0&D\\\lambda_i&-2um_i\end{pmatrix}.
$$
Let $N$ and $M$ be the sums acting on their own two angular and radial factors, respectively. Then $V'=(N/S+M/\delta)V$. Set $G=(Sy^3D^2/B)F$. Multiplying the derivative by $S^2y^4D^3$ gives the polynomial column
$$
 SyD G' + \big[(2y^2-3S)D-2SyD'\big]G
       + yD N^T G + uSy M^T G ,
$$
with $D'=dD/dy$. **direct.py** compares this expression with the binomial residue after clearing common denominators in the polynomial ring. An extra factor $(\lambda_1-2)(\lambda_2-2)$ from a uniform radial array cancels identically on Maxwell legs before specializing. In particular the proof admits a Maxwell dipole.

## Raw normalization

In signature $+---$ write the scalar gravitational and electric potentials as $-h_{vv}/2,-A_v$ at leading order. The gravitational anchor in the tables has Hessian $g_0=1$, while the crossed Maxwell anchor uses the monic polynomial $y^2-1/3$, hence $e_0=2/3$. Put $N_\ell=\lambda(\lambda-2)$. In the all-gravity table each individual raw helicity has $h_{vv}\sim +N_\ell r^\ell H$, and the electric sum therefore has potential $-N_\ell r^\ell H$. In the crossed Maxwell table the sign of the raw metric is reversed. The two-helicity raw electromagnetic potential in either Maxwell vertex has $V_{\rm em}\sim 2\lambda r^\ell H$. These constants specify the stored vertex. They multiply a vanishing residue, so they are stripped when specifying unit physical incident and response fields.

The gravity density in the code is the integrated-by-parts on-shell mixed Ricci vertex. The Maxwell density is $-4\Sigma h^{ij}F_{i\alpha}g^{\alpha\beta}F'_{\beta j}$. The direct test begins with these tensor densities. Its input is independent of the discovery method for the primitive. The algebraic test concerns the decaying obstruction. Absence of an applied log and the lift to physical fields use separate arguments.
