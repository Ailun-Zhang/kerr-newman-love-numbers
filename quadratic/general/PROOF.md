# Factored angular primitives for the cubic density

Let $G$ denote a metric leg and $E$ a Maxwell leg. We compute a coefficient of the local cubic density. If $\rho$ is the density after integrating out the common azimuthal exponential, the result is
$$
 \int_{-1}^1 [r^{-1}]\,\rho(r,y)\,dy=0
$$
for $GGG$ and $GEE$ with arbitrary regular integer harmonics in the ranges below. The bracket denotes the coefficient at large radius with positive sign. The proof gives this coefficient as a single angular derivative. It does not discard finite boundary contributions to a matched action.

## Conventions and reduction

Use unit neutral Kerr mass and signature $+---$, with $u=i a_{\rm Kerr}$, $y=\cos\theta$, $\psi=i\tilde\phi$, $S=1-y^2,\ t=\sqrt S$, and
$$
 \Sigma=r^2-u^2 y^2,\qquad \Delta=r^2-2r-u^2,\qquad
 \delta_\pm=-uS\mp2y,\qquad\Delta(\pm uy)=u\delta_\pm .
$$
The azimuths of the three legs are $m,n,p=-m-n$, and their angular eigenvalues are $a,b,c$, respectively. Here $a,b,c$ denote eigenvalues only. The common phase $e^{(m+n+p)\psi}$ is one. For a single leg write $\lambda=\ell(\ell+1)$, $M$ for its signed azimuth and $H$ for its scalar harmonic with the phase removed. The two angular components obey
$$
 J=S\,\partial_y H,\qquad S\,\partial_y J=(M^2-\lambda S)H .
$$
The radial functions $U$ for gravity and $P$ for Maxwell are the monic horizon-regular polynomials of degrees $\ell+2,\ell+1$, respectively. The ingoing chart absorbs the horizon phase. For a field $R_s$ of spin $s=2,1$,
$$
 \Delta R_s''+[(1-s)\Delta'+2uM]R_s'
  -[\lambda-s(s-1)]R_s=0.
$$
Gravity requires $\ell\ge2$, Maxwell $\ell\ge1$. A prime on a radial field always denotes $d/dr$. Differentiation lowers $s$ by one. In particular $U'$ satisfies the Maxwell radial equation. For either field, all higher derivatives needed in the following pole calculations are fixed by
$$
 \Delta R_s^{(j+2)}
 =[\lambda-s(s-1)-j(j+1-2s)] R_s^{(j)}
  -[(j+1-s)\Delta'+2uM]R_s^{(j+1)} .
$$
This identity follows by differentiating the radial equation $j$ times and using $\Delta''=2$.

### Metric and sign convention

In the coordinate order $(v,r,y,\psi)$, use the null vectors
$$
 e_0=\frac1\Sigma(r^2-u^2,\Delta/2,0,u),\quad e_1=(0,-1,0,0),\quad
 e_{2,3}=\frac{(-\epsilon u t,0,-t,\epsilon/t)}{r-\epsilon uy},
$$
where $\epsilon=+1$ gives $e_2$ and $\epsilon=-1$ gives $e_3$. The nonzero metric pairings are $e_0\cdot e_1=1,\ e_2\cdot e_3=-2$. These fix the inverse metric and all coordinate derivatives in [null_frame.py](null_frame.py).

For a gravity leg of helicity $\epsilon$ define
$$
 z=r-\epsilon uy,\quad w=r+\epsilon uy,\quad
 A=J+\epsilon M H,\qquad G=2(y+\epsilon M)A-\lambda S H,
$$
$$
 \mathcal H_0=G/S,\qquad \mathcal H_1=(\lambda-2)A/t,\qquad \mathcal H_2=\lambda(\lambda-2)H .
$$
Put $d=3$ for positive helicity and $d=2$ otherwise. The nonzero lower-frame components of the unnormalized outgoing-radiation-gauge field are
$$
 \begin{aligned}
 h_{00}&=\frac{U}{w^2}(\mathcal H_2-2\epsilon u t \mathcal H_1/z),\\
 h_{0d}&=-\frac{2z}{w^2}\left[(U'-U/z-U/w)\mathcal H_1
       -\epsilon u t(1/z-1/w)\mathcal H_0 U'\right],\\
 h_{dd}&=\frac{4z^2}{w^2}(U''-2U'/z)\mathcal H_0 .
 \end{aligned}
$$
The sign choice above fixes both raw vertices. A constant rescaling of any leg rescales the identity on both sides. These are not unit-normalized applied potentials.

## 1. Three gravitational legs

Choose helicities $(+,+,-)$. To verify the density directly, use the bilinear Ricci tensor $R_{ij}^{(2)}[h_1,h_2]$, the coefficient of the product of two distinct amplitudes in $R_{ij}$. There is no factorial in this definition. The representative is
$$
 \rho_g=\Sigma\, h_3^{ij} R^{(2)}_{ij}[h_1,h_2].
$$
When moving the role of the test among the three on-shell legs the cubic Einstein action gives the same integrated residue. Terms proportional to a linear field equation vanish. A radial derivative of a Laurent series has zero $r^{-1}$ coefficient, and a smooth angular divergence integrates to zero.

### Why a single component suffices

For each incident field, let $C^i{}_{jk}=\tfrac12g^{i\ell}(\nabla_jh_{\ell k}+\nabla_kh_{\ell j}-\nabla_\ell h_{jk})$. Let $Z^i{}_{jk}=-(h_1)^i{}_\ell C_2^\ell{}_{jk}-(h_2)^i{}_\ell C_1^\ell{}_{jk}$. In the displayed null frame both incident fields annihilate the totally null plane $\mathcal N=\{1,2\}$ and map its complement $\mathcal C=\{0,3\}$ into $\mathcal N$ after raising one index. The plane is preserved by derivatives along itself. The connection variation maps $\mathcal N$ into $\mathcal N$, vanishes on two arguments in $\mathcal N$, and has zero trace. Consequently $Z$ has upper index in $\mathcal N$ and both lower indices in $\mathcal C$. The bilinear Ricci also annihilates $\mathcal N$. Only $R^{(2)}_{33}$ survives contraction with the opposite helicity. The all-equal helicity contraction is zero. The implementation checks these component statements directly.

A useful small calculation of $R^{(2)}_{33}$ follows. On each incident leg write $(A_0,B_0,C_0)=(h_{00},h_{03},h_{33})$, put $v_0=1/(r-uy),\ w_0=1/(r+uy)$, and define
$$
 k=\frac{utv_0(v_0-w_0)}4,\quad l=\frac{utv_0(v_0+w_0)}4,\quad
 d=\frac{(ry-u)v_0^2}{t},\qquad
 D_1=-\partial_r,\quad D_2=v_0(-t\partial_y+M/t).
$$
Use the azimuth of the operand in $D_2$. The two diagonal blocks of $C^i{}_{3j}$, ordered by $\mathcal C$ and $\mathcal N$, and the mixed field are
$$
 \begin{aligned}
 B_{\mathcal C}&=\begin{pmatrix}
 (w_0B_0-D_1 B_0)/2-lC_0 & w_0 C_0-D_1 C_0/2\\
 (w_0-v_0)A_0/2+[(4k+d)B_0+D_2B_0]/4 &
 (w_0-v_0)B_0+d C_0/2+D_2 C_0/4
 \end{pmatrix},\\
 B_{\mathcal N}&=\begin{pmatrix}
 (v_0-w_0/2)B_0+l C_0+D_1 B_0/2 &
 (v_0+w_0)A_0+[(4k+d)B_0+D_2 B_0]/2\\
 (w_0-v_0)C_0/2-D_1 C_0/4 &
 -w_0 B_0-d C_0/2-D_2 C_0/4
 \end{pmatrix},\\
 M_h&=\begin{pmatrix}A_0&B_0\\-B_0/2&-C_0/2\end{pmatrix}.
 \end{aligned}
$$
With $\mathcal Z=-M_{h_1}B_{\mathcal C,2}-M_{h_2}B_{\mathcal C,1}$, use **one-based** indices on this two-by-two matrix,
$$
 R^{(2)}_{33}=(D_1+v_0-3w_0)\mathcal Z_{12}
 +(D_2+4k+3d)\mathcal Z_{22}+4w_0\mathcal Z_{21}
 -2\operatorname{tr}\left(B_{\mathcal C,1}B_{\mathcal C,2}
                             +B_{\mathcal N,1}B_{\mathcal N,2}\right).
$$
This is an alternative to constructing the full perturbed tensor. [null_blocks.py](null_blocks.py) checks these matrices and the displayed component against [gravity.py](gravity.py), which uses the full connection. Moving a derivative off the second-order connection changes the density by the coordinate divergence of $\Sigma h_3^{ij}Z^\mu{}_{ij}$. The full check verifies the divergence before taking a residue.

### Pole and primitive

For $i=1,2$ define
$$
 A_i=J_i+m_iH_i,\qquad G_i=2(y+m_i)A_i-\lambda_i S H_i,
\quad X_i=(\lambda_i-2)(A_i+\lambda_i yH_i)U_i,
\quad L_i=uG_i U_i'-(\lambda_i-2)A_i U_i.
$$
For the test put $C_3=J_3-pH_3$ and $G_3=2(y-p)C_3-cSH_3$. The radial test factor is isolated by
$$
 R^{(2)}_{33}=\frac{r-uy}{S(r+uy)^8}\,\mathcal P_{33},\qquad
 \rho_g=\frac{G_3[(r+uy)U_3''-2U_3']}{S^2(r+uy)^6}\,\mathcal P_{33}.
$$
The component formula above gives polynomial $\mathcal P_{33}$ in the radial and angular fields and their indicated derivatives. There is a single radial pole at $r=-uy$. With all radial quantities on the right evaluated there,
$$
 \boxed{\operatorname{Res}_{r=-uy}\rho_g=
 \frac{d}{dy}\left\{\frac{2}{S\delta_-}
 \left[(c-2)L_1L_2(C_3\delta_- U_3^{(4)}-G_3 U_3''')
     +2G_3(X_1L_2+L_1X_2)U_3^{(4)}\right]\right\}.}
$$
For the left side, set $z=r+uy$ and select the coefficient of $z^5$ in $z^6\rho_g$. The coefficient from the isolated test field at order $k$ is $(k-2)U_3^{(k+1)}/k!$. For the right side use $dU_i^{(k)}(-uy)/dy=-uU_i^{(k+1)}(-uy)$.

## 2. One metric and two Maxwell legs

Choose helicities $(-1,+1,-1)$ and use $U,P,Q$ for the three radial functions. For a Maxwell leg of azimuth $M$, angular data $H,J$, radial function $R$ and helicity $\epsilon$, set
$$
 K=J-\epsilon M H,\qquad
 A_v=-\frac{\lambda H R+\epsilon u K R'}{r-\epsilon uy},
\quad A_r=0,\quad A_y=-K\frac{(r+\epsilon uy)R'-R}{S},\qquad
 A_\psi=uS A_v-\epsilon S A_y .
$$
Let $F=dA$. The chosen complex orientation has $*F=i\epsilon F$. The same-duality Maxwell pair has trace-only symmetric contraction, so its pairing with the trace-free metric vanishes. Interchanging the Maxwell legs and reflecting the equator generate all remaining helicities. The unnormalized metric above has the opposite sign to the mixed-vertex metric in the [paired calculation](../residues/DIRECT.md). Use $\rho_e=4\Sigma h^{ij}F_{i\alpha}g^{\alpha\beta}\widetilde F_{\beta j}$ with the present sign.

Set
$$
 A=m H_1-J_1,\quad B=n H_2-J_2,\quad B_+=n H_2+J_2,\quad C_3=-p H_3-J_3,
\quad G=2(m-y)A-a S H_1,\quad W=ay H_1-A .
$$
For $z=r-uy,\ w=r+uy$, multiplication of the three fields gives
$$
 \begin{aligned}
 \rho_e=\frac{8 C_3 Q''}{S^2z^3}\big\{&
 [-4r(a-2)S A U+(2(a-2)zw S A+4u^2y S G)U']
 [bH_2P-(uB+bzH_2)P']\\
 &+S(a-2)z^2 B(aw H_1-2uA)U P''
 +b z^2 G B_+ (wU''-2U')P\big\}.
 \end{aligned}
$$
Here $H_i$ denotes the scalar harmonic on leg $i$. The only finite pole is $r=uy$. At this pole define
$$
 L_g=(a-2)A U-uG U',\qquad L_1=bH_2P-uB P',\qquad
 L_2=C_3 Q'-\delta_+ H_3 Q'' .
$$
The primitive is
$$
 \boxed{\operatorname{Res}_{r=uy}\rho_e=
 \frac{d}{dy}\left\{\frac8{S\delta_+}
 [c S L_g L_1 L_2-2C_3 Q''(S(a-2) W U L_1+y b B_+P L_g)]\right\}.}
$$
The left side is the coefficient of $z^2$ in $z^3\rho_e$. On the right use $dR^{(k)}(uy)/dy=uR^{(k+1)}(uy)$. [maxwell.py](maxwell.py) tests the four-dimensional density against this factored numerator before using the radial equations. It also checks electromagnetic duality for both signs.

## 3. How to verify both identities

Reduce all radial derivatives by the recurrence above. On the gravitational side choose the pairs $(U_1,U_1'),(U_2,U_2'),(U_3'',U_3''')$. On the Maxwell side choose $(U,U'),(P,P'),(Q',Q'')$. With the three angular pairs $(H_i,J_i)$ this makes six two-component factors. Both sides of either identity are multilinear in those factors. Thus 64 polynomial differences suffice per vertex after clearing the common denominators. The check is over $\mathbb Q[u,y,a,b,c,m,n]$, with no numerical degree or spin substitution. [primitives.py](primitives.py) calculates both sides from these formulas.

At real nonzero subextremal spin neither $\delta_+$ nor $\delta_-$ vanishes for real $y$. Each angular pair is $O(S^{|m_i|/2})$. If $\sum_i|m_i|\ge4$ the endpoints therefore vanish. In the exceptional cases set $h_i=|m_i|,\ e=\pm1$ and write $H_i=S^{h_i/2}P_i$. Normalize $P_i(e)=1$ and use
$$
 P_i'(e)=\frac{\lambda_i-h_i(h_i+1)}{2e(h_i+1)},\qquad
 S^{-h_i/2}J_i=S P_i'-h_i y P_i .
$$
For $\sum h_i=2$ only the two endpoint values are needed. For three zero azimuths the first derivatives are needed as well. The numerator after stripping the angular factors is divisible by $(y-e)^{2-\sum h_i/2}$ separately for all eight radial products. The seven signed triples, two endpoints and eight radial products give 112 divisibility tests per vertex. This also shows why it is safe to use the Maxwell dipole here. Its radial solution is $P_2=(r-1)^2+2uM(r-1)-(1+u^2)+2u^2M^2$, smooth in the ingoing chart. For $M=0$ its $A_\psi$ vanishes at both axes and it has no net monopole flux. For $M=\pm1$ the azimuthal integral is zero. [signed_legs.py](signed_legs.py) checks all six helicity and azimuth choices.

Finally, for a rational radial function with just one finite pole the coefficient $[r^{-1}]$ is its residue at that pole. The two primitive formulas therefore prove the integrated cancellation. At $u=0$ continue the Laurent coefficient of the original regular-polynomial density. It has no negative powers of spin. A real-frequency generalization, the existence of a stationary constrained sector, and the finite part of a radial integral do not follow from this identity.
