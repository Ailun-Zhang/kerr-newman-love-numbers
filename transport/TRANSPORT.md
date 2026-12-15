# Affine radial transport on a neutral Kerr background

## Scope and statement

This is a local reconstruction lemma in the angular variables, with explicit radial fundamental solutions. It uses stationary linearized Einstein and Maxwell equations on **neutral** Kerr. All Maxwell sources and Ricci sources are prescribed. Trace-reverse any prescribed Einstein-tensor source with the background metric first. On a neutral background a first-order metric change does not change the linear Maxwell equations. A physical application at a higher perturbative order must first move all known lower-order terms to the sources.

Use ingoing Kerr coordinates $(v,r,y,w)$, mass $M$ and specific angular momentum $a$. The signature is $+---$, $w=i\phi_{\rm in}$, $u=ia$, $y=\cos\theta$, $S=1-y^2$, $c=uy$, $\Sigma=r^2-c^2$, and $\Delta=r^2-2Mr-u^2$. Work on $S\ne0$, locally in angle, with $\Sigma\ne0$ at the initial radius. Use the curvature convention $R^a{}_{bcd}=\partial_c\Gamma^a_{db}-\partial_d\Gamma^a_{cb}+\cdots$ and ${\rm Ric}_{bd}=R^a{}_{bad}$. A prime means $\partial_r$. Any Fourier mode $e^{mw}$ is allowed by the transport calculation itself.

Let
$$
 k=\partial_r,\qquad T=\partial_v,\qquad N=dv+n_A dx^A,\qquad
 (x^A)=(y,w),\qquad n_A=(0,uS),\qquad E_A=\partial_A-n_A T .
$$
The metric, its stationary radial-gauge perturbation and a Maxwell potential in radial gauge have the form
$$
 \begin{aligned}
 g&=-2N\,dr+fN^2+2V_A N\,dx^A+q_{AB}dx^A dx^B,\\
 h&=zN^2+2p_A N\,dx^A+H_{AB}dx^A dx^B,\qquad
 a=A N+b_A dx^A,\\
 f_0&=1-2Mr/\Sigma,\qquad V_{0A}=-n_A,\qquad
 q_0=\Sigma\gamma,\qquad \gamma=\mathrm{diag}(-1/S,S).
 \end{aligned}                                                     \tag{1}
$$
Products of one-forms in the metric denote symmetric products. The subscript 0 indicates Kerr. Write $e_\sigma=E_y+\sigma E_w/S$, $d=\sigma c$, $\sigma=\pm1$. A lower label $\sigma$ denotes evaluation on this vector. An upper label $\sigma$ on a vector denotes its expansion coefficient in this basis.

**Lemma.** Suppose the known quantities are the Ricci sources $\delta{\rm Ric}_{kI}$ for $I=k,E_A,T$, the current $J_k=k^\nu\nabla_\mu (da)^\mu{}_\nu$, the two affine extreme linearized Weyl components $\delta C_{k e_\sigma k e_\sigma}$, and $da(k,e_\sigma)$ for both signs. Suppose they are rational in $r$ with poles in $\{c,-c\}$, with angular coefficients differentiable as often as used below. Equivalently one may use a regular stripped tetrad as explained below. A full solution in radial gauge necessarily solves a triangular system in the order
$$
      H\longrightarrow p\longrightarrow z,\qquad b\longrightarrow A .
$$
The angular derivatives of earlier blocks that enter later blocks can be included with finitely many auxiliary variables. The **full coupled zero-input system** has a rational fundamental matrix with both matrix and inverse poles allowed only at $\pm c$. For rational sources the solution is rational plus at most a single logarithm of each distinct pole factor, with rational coefficients. The enlarged system, including a constant for the prescribed sources, is meromorphically equivalent to a first-order Fuchsian system with at most simple poles at $c,-c,\infty$. The gravitational and electromagnetic residual gauge generators are rational in $r$ with the same allowed poles.

No statement about the remaining field equations, choice of integration data, smooth angular completion, absence of logarithms, matching, or physical response follows without further input. This lemma also applies to a formal solution at infinity. Section 6 describes the gauge dependence of that assertion.

### Tetrad conversion

Define the horizon-regular vectors for the stripped projection by
$$
 \hat n=-\frac{k}{2\Sigma},\qquad
 \hat b_\sigma=-\frac{\sqrt S}{r-\sigma c}e_{-\sigma}.
$$
The common Kinnersley vectors with the boost and unit normalization restored are $n_{\rm K}=\Delta\hat n$ and $b_{\rm K}=\hat b_\sigma/\sqrt 2$. Thus the affine Weyl evaluation is obtained from $\delta C(n_{\rm K},b_{\rm K},n_{\rm K},b_{\rm K})$ by multiplication by $8\Sigma^2(r-\sigma c)^2/(S\Delta^2)$. For $da(n_{\rm K},b_{\rm K})$ the corresponding multiplier is $2\sqrt2\Sigma(r-\sigma c)/(\sqrt S\,\Delta)$. Apply the chosen NP signs and index order separately. First-order tetrad changes in the extreme Weyl scalars drop out by the repeated principal directions of Kerr. Equivalently the background has zero boost-weight $-1,-2$ Weyl components in a principal frame, and the equal-helicity projection kills the possible screen trace. The Maxwell background vanishes. When the input is a bare Kinnersley scalar, its divisibility by the indicated $\Delta$ power must be justified. A statement about its pole set alone does not perform that conversion.

## 1. Exact screen curvature and the first three gravitational integrations

Allow arbitrary stationary $f,V,q$ in (1) during this calculation, keeping $N$ fixed. Set $Q=q^{-1}$, $D=dN$, so $D_{yw}=-2c$. In the frame $(k,T,E_A)$,
$$
 g^{-1}=\begin{pmatrix}-f+V_CV^C&-1&V^B\\ -1&0&0\\ V^A&0&Q^{AB}\end{pmatrix},
 \qquad V^A=Q^{AB}V_B .
$$
Since $k^\flat=-N$, $\nabla_k k=0$, and $[k,E_A]=0$, one has
$$
 B_{AB}=g(\nabla_{E_A}k,E_B)=\tfrac12(q'_{AB}-D_{AB}),\qquad
 R_{kAkB}=-\tfrac12 q''_{AB}+(B Q B^{\mathsf T})_{AB}.             \tag{2}
$$
Indeed, contract $R(k,E_A)E_B$ with $k$. The first term is $-B'_{AB}$ and the other is $g(\nabla_{E_A}k,\nabla_{E_B}k)$. Each derivative of $k$ is perpendicular to $k$, so only its screen part contributes.

On the background $B_0=r\gamma-D/2$, $B_0 Q_0 B_0^{\mathsf T}=\gamma$ and $R^{(0)}_{kAkB}=0$. The row $(1,\sigma/S)$ is a left eigenvector of $B_0 Q_0$ with eigenvalue $\beta_\sigma=1/(r-\sigma c)$. Varying (2), including $\delta Q=-Q_0 H Q_0$, gives
$$
 H_{\sigma\tau}''-(\beta_\sigma+\beta_\tau)H_{\sigma\tau}'
            +2\beta_\sigma\beta_\tau H_{\sigma\tau}
       =-2\,\delta R_{k e_\sigma k e_\tau}.                       \tag{3}
$$
For equal signs the right side is $-2\,\delta C_{k e_\sigma k e_\sigma}$, since $e_\sigma$ is background null and the background is Ricci flat. For opposite signs use
$$
 \delta{\rm Ric}_{kk}=Q_0^{AB}\,\delta R_{kAkB}
       =-\frac{S}{\Sigma}\,\delta R_{k e_+ k e_-}.
$$
This last equality uses $q_0(e_+,e_-)=-2\Sigma/S$. No unknown $p,z$ enters (3).

## 2. Mixed Ricci identities and the remaining gravitational integrations

Here are full formulas for the forcing terms, including all angular derivatives. Use $L=\sqrt{\det q/\det\gamma}$, with the local branch $L_0=\Sigma$, and define
$$
 \begin{aligned}
 \vartheta &= L'/L, &
 {\cal D} X&=L^{-1}(LX)',&
 {\rm div}\,X&=L^{-1}\partial_B(LX^B),\\
 U^B{}_A&=Q^{BC}q'_{CA},&
 W^B&=Q^{BC}V'_C,&
 D^{AB}&=Q^{AC}Q^{BD}D_{CD},\\
 t^B&=V_A D^{AB},&
 C^B_*&={\cal D}t^B+L^{-1}\partial_A(LD^{AB}),&
 D^2_*&= D_{AB}D^{AB}.
 \end{aligned}
$$
In the divergence of a matrix only the first index is differentiated and contracted. $L$ is the coordinate volume density up to a constant phase. The following stationary identities are exact, with $kA$ denoting $(k,E_A)$,
$$
\begin{aligned}
 2{\rm Ric}_{kA}={}&
 {\cal D}(-V'_A+V^B q'_{BA})+{\rm div}\, U_{\cdot A}
 -D_{AB}W^B
 -\tfrac12 (\partial_A q_{BC})(Q q' Q)^{BC}-2\partial_A\vartheta\\
 &-\tfrac12 V_A D^2_*+q_{AB} C^B_* ,\\[2mm]
 2{\rm Ric}_{kT}={}&
 {\cal D}(-f'+ V^B V'_B)+{\rm div}\,(W+t)
       -\tfrac12 f D^2_*+V_B C^B_* .
\end{aligned} \tag{4}
$$

To derive (4), use $k^\flat=-N$, ${\cal L}_k g=g'$ and $\nabla_a k^a=\vartheta$. Commuting the two covariant derivatives of $k$ gives in a **coordinate** basis
$$
 2{\rm Ric}_{ki}
 =L^{-1}\partial_a(L K^a{}_i)
   -\tfrac12(\partial_i g_{ab})(g^{-1}g'g^{-1})^{ab}
   -2\partial_i\vartheta
   +g_{ib}L^{-1}\partial_a(LD^{ab}),\qquad K=g^{-1}g'.             \tag{5}
$$
The plus sign on the last term follows from $2\nabla_i k_b=g'_{ib}-D_{ib}$. In (5), $D^{ab}$ is the full spacetime raised two-form. Its $rB$ entries are $t^B$, its $AB$ entries are the displayed $D^{AB}$, and $D^{av}=-n_BD^{aB}$. In particular $N_b L^{-1}\partial_a(LD^{ab})=-D^2_*/2$.

For the first term of (5), the $r,B$ entries of $K(T)$ are $-f'+V^B V'_B,W^B$, while those of $K(E_A)$ are $-V'_A+V^B q'_{BA},U^B{}_A$. Moving the projection $E_A=\partial_A-n_A T$ inside the divergence adds $(\partial_B n_A)W^B$. For the second term use
$$
 (\partial_A g_{ab})(g^{-1}g'g^{-1})^{ab}
       =(\partial_A q_{BC})(Qq'Q)^{BC}+2(\partial_A n_B) W^B .
$$
Together the two derivatives of $n$ give $-D_{AB}W^B$. The last term of (5) projected on $E_A$ is $-V_A D^2_*/2+q_{AB} C^B_*$, and its projection on $T$ is ${\rm div}\,t-fD^2_*/2+V_B C^B_*$. This proves (4).

For the linearized equations evaluate (4) at $q=q_0+\epsilon H,\ V=V_0+\epsilon p,\ f=f_0+\epsilon z$, keeping the first-order terms. The first equation of (4) contains no $f$. Move its terms in $H$ to the source. Write $j=2r/\Sigma$. With $H=0$, $U=jI$, $\vartheta=j$, $D^2_*=-8c^2/\Sigma^2$, $\delta t=-Q_0D Q_0p$ in column notation. Thus
$$
\begin{aligned}
2\delta{\rm Ric}_{kA}[0,p,z]
  &=(\partial_r+j)(-p'+jp)_A-(D Q_0p')_A
       +4c^2p_A/\Sigma^2
       -[q_0(\partial_r+j)(Q_0 D Q_0p)]_A\\
  &=-p''_A +\big(2/\Sigma+4c^2/\Sigma^2\big)p_A
           -(2D Q_0p')_A+j(D Q_0p)_A .
\end{aligned}
$$
The row for $e_\sigma$ is a left eigenvector of $D Q_0$ with eigenvalue $-2d/\Sigma$. Consequently
$$
 2\delta{\rm Ric}_{k e_\sigma}[0,p,z]
       =-p_\sigma''+\frac{4d}{\Sigma}p_\sigma'
                    +\frac{2}{(r+d)^2}p_\sigma .                    \tag{6}
$$
Writing $p_\sigma=P_\sigma/(r+d)^2$ reduces the homogeneous equation to $\Sigma P_\sigma''-4rP_\sigma'+4P_\sigma=0$.

With $H,p$ determined, use the second equation of (4). Subtract its evaluation at $[H,p,0]$ from the given linearized source. The remaining operator is
$$
 2\delta{\rm Ric}_{kT}[0,0,z]
       =-z''-jz'+\frac{4c^2}{\Sigma^2}z
       =:-{\cal L}_0 z .                                          \tag{7}
$$
All derivative couplings to previously determined variables are explicit in (4). These equations divide by no power of $\Delta$, $f_0$, $c$, or $r$ separately.

## 3. Maxwell integrations

Write ${\cal F}=da$. Since $N(k)=N(E_A)=0$, $[k,E_A]=0$ and $a_k=0$,
$$
  b'_A={\cal F}(k,E_A).
$$
Recover both components from the two extreme projections. To obtain $A$, put $s^A=Q_0^{AB}b'_B$ and $B^b_{AB}=\partial_A b_B-\partial_B b_A$. All metric quantities in the next formula are background quantities,
$$
 \begin{aligned}
 J_k&=-N_\nu L^{-1}\partial_a(L{\cal F}^{a\nu})\\
   &=(\partial_r+j)(A'-V^A b'_A)-{\rm div}\,s
          + V^A D_{AB}s^B+\tfrac12 D^{AB}B^b_{AB}
          +\tfrac12 A D^2_* .
 \end{aligned} \tag{8}
$$
Indeed $N_\nu{\cal F}^{r\nu}=-A'+V^A b'_A$, $N_\nu{\cal F}^{B\nu}=s^B$ and ${\cal F}^{AB}=V^A s^B-V^B s^A+Q^{AC}Q^{BD}(B^b_{CD}+A D_{CD})$. The product rule gives the last three terms in (8). The remaining $A$-operator is precisely ${\cal L}_0$ of (7).

## 4. A rational fundamental matrix for the coupled equations

### 4.1. Scalar pairs

The following pairs refer to the dependent variables in (1), without any further rescaling. $W=Y_1Y'_2-Y'_1Y_2$. Each entry follows by direct differentiation.

| Equation | $Y_1$ | $Y_2$ | $W$ |
|---|---|---|---|
| $H_{\sigma\sigma}$ | $r-d$ | $(r-d)^2$ | $(r-d)^2$ |
| $H_{+-}$ | $r$ | $r^2+c^2$ | $\Sigma$ |
| $p_\sigma$ | $r/(r+d)^2$ | $(r^4-6c^2r^2-3c^4)/(r+d)^2$ | $3(r-d)^2/(r+d)^2$ |
| $z,A$ | $r/\Sigma$ | $(r^2+c^2)/\Sigma$ | $1/\Sigma$ |

The homogeneous $b_A$ equations have constant solutions. Each scalar second-order equation has at most simple poles in its first-derivative coefficient and double poles in its zeroth-order coefficient. These coefficients are $O(r^{-1})$ and $O(r^{-2})$ at infinity. The table works even at $c=0$, where the screen pair spans $r,r^2$, the mixed pair spans $r^{-1},r^2$, and the scalar pair spans $r^{-1},1$. The apparent zero of an individual solution at $r=0$ when $c\ne0$ does not create a Wronskian zero.

It is essential to check the **couplings**. Rational diagonal pairs alone need not give a rational fundamental matrix for a triangular system. We now construct it by solving all zero-input equations, including the forcing induced by earlier blocks. All free data below are angular functions.

### 4.2. Screen to mixed components

Set $\partial_\sigma=\partial_y+\sigma S^{-1}\partial_w$ on stationary scalar functions. In this subsection write $S_y=\partial_y S$, leaving primes for $\partial_r$. Introduce
$$
 \eta=\tfrac12 {\rm tr}(Q_0 H),\qquad K_\sigma=H_{\sigma\sigma}/\Sigma .
$$
For zero screen input, the first two rows of the table imply
$$
 \eta=\frac{(r^2+c^2)E+rG}{\Sigma},\qquad
 K_\sigma=L_\sigma+\frac{B_\sigma}{r+d}.                          \tag{9}
$$
In particular ${\cal L}_0\eta=0$. One recovers $H$ via
$$
 H/\Sigma=\eta\gamma+\tfrac14\sum_\sigma K_\sigma
                    (dy+\sigma S\,dw)^2 .
$$

For reproducibility, the full $H$-dependent part of the first equation (4), prior to (9), is
$$
 \begin{aligned}
 2\delta{\rm Ric}_{k e_\sigma}[H,0,0]
 &= {\cal T}_\sigma(\eta)+{\cal K}_\sigma(K_\sigma),\\
 {\cal T}_\sigma(\eta)
 &=-\sigma u(\eta''+2j\eta')-\partial_\sigma\eta'
   +\frac{8\sigma u c^2}{\Sigma^2}\eta-\frac{2\sigma u}{(r-d)^2}\eta
   +\frac{2cu}{\Sigma}\eta'-\frac{2d}{\Sigma}\partial_\sigma\eta,\\
 {\cal K}_\sigma(K)
 &=-\frac{\sigma u S}{2}(K''+jK')-\frac S2\partial_{-\sigma}K'
       - S_y K'+\frac{\sigma u S}{(r+d)^2}K+\frac{cu S}{\Sigma}K'.
 \end{aligned} \tag{10}
$$
Here are intermediate checks on the variation. With $P=Q_0H$, one has $\delta U=P'$, $\delta\vartheta=\eta'$, $\delta D^{AB}=-2\eta D_0^{AB}$, $\delta t=-2\eta t_0$, and
$\delta C_*^B=-2\eta C_{*0}^B-\eta' t_0^B-(\partial_A\eta)D_0^{AB}$.
Also $e_\sigma^A(q_0)_{AB}C^B_{*0}=2\sigma u/(r-d)^2$. Substitution in (4) gives (10). In particular the angular divergence of $P'$ contains $(\partial_y\ln\Sigma)(P')^y{}_A$. Its tracefree part produces the final $cu S K'/\Sigma$ term. Dropping that term would spoil the following cancellation.

Use $\eta'+2d\eta/\Sigma=-(G-2dE)/(r+d)^2$ and $K'_\sigma=-B_\sigma/(r+d)^2$ in (10). The result is
$$
 \begin{aligned}
 2\delta{\rm Ric}_{k e_\sigma}[H,0,0]&=\frac{F_\sigma}{(r+d)^2},\\
 F_\sigma&=\partial_\sigma(G-2dE)+\sigma u S L_\sigma
        +\tfrac12 S\partial_{-\sigma} B_\sigma+S_y B_\sigma .
 \end{aligned} \tag{11}
$$
The derivative in the first term acts on $d=\sigma uy$ as well. In (6) write $p_\sigma=P_\sigma/(r+d)^2$. The required equation is
$\Sigma P_\sigma''-4rP_\sigma'+4P_\sigma=\Sigma F_\sigma$.
Since the left side evaluated on $r^2+c^2$ is $-2\Sigma$, the full mixed solution is
$$
 p_\sigma=\sum_{i=1}^3 C_{\sigma i}\frac{P_i}{(r+d)^2},
 \quad (P_1,P_2,P_3)=(r,r^4-6d^2r^2-3d^4,r^2+d^2),\quad
 C_{\sigma3}=-F_\sigma/2 .                                      \tag{12}
$$
The other two $C_{\sigma i}$ for each sign are arbitrary.

### 4.3. Mixed components to the last metric component

The second identity (4) separates into
$$
 2\delta{\rm Ric}_{kT}=-{\cal L}_0 z+T_H+T_p,\qquad
 T_H=-f'_0\eta'-8c^2(f_0-1)\eta/\Sigma^2 .
$$
For the $p$ part, cancellation of the terms involving $\partial_B D^{AB}$ gives
$$
 T_p=V_0^{\,A}p_A''+{\rm div}(Q_0p')
    -\tfrac12 D_0^{AB}(\partial_A p_B-\partial_B p_A)-t_0^A p'_A.
$$
The cancellation for $T_H$ uses
${\rm div}\, t_0+V_{0B} C_{*0}^B=D^2_{*0}/2$, obtained from $V_{0A}=-n_A$.
Introduce ${\cal B}_\sigma X=\partial_{-\sigma}(S X)$. In helicities $p_y=(p_++p_-)/2,\ p_w=S(p_+-p_-)/2$, whence
$$
 T_p=-\frac1{2\Sigma}\sum_\sigma
 \left[
   {\cal B}_\sigma p_\sigma'+\frac{2d}{\Sigma}{\cal B}_\sigma p_\sigma
  +\sigma u S\left(p_\sigma''+\frac{2d}{\Sigma}p_\sigma'\right)
 \right].                                                       \tag{13}
$$
Write $Y_i=P_i/(r+d)^2$, with the three $P_i$ of (12). The table below supplies primitives $U_i,V_i$, here scalar functions unrelated to the matrices in (4). The identities to verify by differentiation are
$$
 {\cal L}_0 U_i=\frac{Y_i'+2dY_i/\Sigma}{\Sigma},\qquad
 {\cal L}_0 V_i=\frac{(\partial_r+2d/\Sigma)(\partial_d+\partial_r)Y_i}{\Sigma},
 \qquad \Sigma=r^2-d^2.
$$
In $\partial_d$ all $d$ dependence is varied at fixed $r$.

| $i$ | $U_i$ | $V_i$ |
|---|---|---|
| 1 | $-1/[2(r+d)^2]$ | $1/(r+d)^3$ |
| 2 | $(2d^4-2d^3r+4d^2r^2+dr^3+r^4)/[(r-d)(r+d)^2]$ | $-4d^2(d^2+2dr+5r^2)/[(r-d)(r+d)^3]$ |
| 3 | $2dr/[(r-d)(r+d)^2]$ | $(r-d)/(r+d)^3$ |

Using $\partial_y d=\sigma u$, (13) and the table, the complete last equation at zero input integrates to
$$
 z=\frac{rZ_1+(r^2+c^2)Z_2}{\Sigma}
     +M\frac{4c^2 r E+(r^2+c^2)G}{\Sigma^2}
     -\tfrac12\sum_{\sigma,i}
           \left[ U_i\,{\cal B}_\sigma C_{\sigma i}
                       +\sigma u S V_i C_{\sigma i}\right].       \tag{14}
$$
The first term is arbitrary, the middle term solves ${\cal L}_0 z=T_H$ by differentiation, and the sum solves ${\cal L}_0 z=T_p$. This proves rationality for the entire gravitational zero-input hierarchy.

### 4.4. Maxwell and the rational-source conclusion

For zero Maxwell input $b_A=b_A^0$ is free and independent of $r$. Since $D^{yw}_0=2c/\Sigma^2$ and ${\cal L}_0(1/\Sigma)=2/\Sigma^2$, (8) gives
$$
 A=\frac{rA_1+(r^2+c^2)A_2}{\Sigma}
           -\frac{c}{\Sigma}(\partial_y b_w^0-\partial_w b_y^0).    \tag{15}
$$
This also holds when the two radial poles coincide.

To turn these expressions into a fundamental matrix, include all needed angular derivatives in the state. Equations (4) and (8) require at most one angular derivative of an earlier variable in each step. Include up to two angular derivatives of $H$, one of $p,b$, and the corresponding radial first derivatives for the second-order variables. Replace $b'$ by its source where needed. With a fixed Fourier mode only $y$ derivatives need be included. This gives $3\times 2\times3+2\times2\times2+2=28$ gravitational variables and $2\times2+2=6$ Maxwell variables. Take angular derivatives before specializing to the chosen angle, especially before setting $c=0$.

Use as integration data the corresponding angular jets of the free coefficients in (9), (12), (14) and (15). The map ${\cal Y}$ from these data to the state is block lower triangular, ordered by $H,p,z,b,A$, and within each block by increasing angular jet order. Its diagonal blocks are the scalar fundamental matrices in Section 4.1 up to invertible changes of basis. For example the shear basis in (9) is $\Sigma,\Sigma/(r+d)$, which is related to $(r-d)^2,r-d$ by a determinant-one triangular transformation. The trace basis follows from $H_{+-}=-2\Sigma\eta/S$. Differentiating the formulas introduces only lower jets of the same data in addition to these diagonal blocks. Thus the Wronskians show that both ${\cal Y}$ and ${\cal Y}^{-1}$ are rational in $r$ with poles allowed only at $\pm c$, including the merged case. Arbitrary jets are attainable locally by choosing the free smooth angular functions.

For any rational forcing vector $F(r)$, containing the prescribed sources and their required angular derivatives, the state is
$$
 U(r)={\cal Y}(r)\left[C+\int^r {\cal Y}^{-1}(s)F(s)\,ds\right].   \tag{16}
$$
This is **one quadrature of rational functions**. No nesting is required. The source assumption is understood locally with differentiable angular coefficients and locally bounded powers of $\Sigma^{-1}$. Consequently each component is of the form
$$
 R_0(r)+\sum_{a\in\{c,-c\}_{\rm distinct}} R_a(r)\log(r-a),
$$
with rational coefficients and only the same allowed poles. The full vector coefficient $R_a$ is ${\cal Y}\,{\rm Res}_{r=a}({\cal Y}^{-1}F)$, a homogeneous solution. Choices of logarithm branch shift only the homogeneous part. At $c=0$ take a single residue for the merged pole. The original fundamental formulas have a smooth limit there away from $\Sigma=0$. Individual residues of a separated partial-fraction decomposition need not be smooth in the collision parameter.

For a direct regular-singularity statement, write ${\cal Y}^{-1}F=P'+\sum_a v_a/(r-a)$ by integrating the polynomial part and higher poles term by term to form a rational vector $P$. With an appended constant component $1$, the transformation $U={\cal Y}(\widetilde U+P)$ is a meromorphic matrix transformation. The resulting equations are $\widetilde U'=\sum_a v_a/(r-a)$, $1'=0$. The connection has simple poles at most at $\pm c$ and at infinity in the coordinate $1/r$. In particular formal solutions at infinity are convergent Laurent-log expansions in the radial variable. The lemma leaves the residues unrestricted. A nonzero pair of opposite residues may produce a log-free expansion at infinity while retaining two separate finite-pole logarithms.

## 5. Residual gauges

Consider a stationary infinitesimal diffeomorphism $X=\alpha T+\rho k+X^A E_A$ and a Maxwell gauge parameter $\lambda$, with variations $h\mapsto h+{\cal L}_Xg_0$, $a\mapsto a+d\lambda$. The neutral background potential is taken zero. In the frame of (1) the preserving conditions are
$$
 \begin{aligned}
 0&=-2\alpha',\\
 0&=(q_0)_{AB}(X^B)' + V_{0A}\alpha' -\partial_A\alpha + D_{AB}X^B,\\
 0&=f_0\alpha'-\rho'+V_{0A}(X^A)',\qquad 0=\lambda'.
 \end{aligned}                                                    \tag{17}
$$
The twist sign follows from $[E_A,E_B]=-D_{AB}T$. Since $\gamma^{-1}D$ has eigenvalue $2d$ on $e_\sigma$, put $a^\sigma_\alpha=(\gamma^{-1}d_{\rm ang}\alpha)^\sigma$. Equation (17) gives
$$
 \begin{aligned}
 \alpha&=\alpha_0,\qquad
 X^\sigma=\frac{(r+d)C^\sigma-a^\sigma_\alpha}{r-d},
 \qquad
 \rho=V_{0A}X^A+\rho_0,\qquad\lambda=\lambda_0 .
 \end{aligned} \tag{18}
$$
All free functions in (18) depend only on angles. This exhausts the stationary residual family. The radial rationality statement even holds for a generator that need not be stationary. In that case allow all free functions to depend also on $v$, replace $\partial_A\alpha$ by $E_A\alpha$ in (17) and in the definition of $a_\alpha^\sigma$, and add $-\partial_v\alpha$ to the left side of the third condition in (17). Since $\alpha'=0$, this simply adds $-r\partial_v\alpha$ to $\rho$ in (18). No classification of Killing fields is required.

## 6. What a log-free gauge at infinity supplies

For a given stationary $h,a$ before gauge fixing, the right sides of the preserving equations for the Lie and Maxwell variations in (17) are $-h_{kk},-h_{kA},-h_{kT},-a_k$ in order. Write the expression (18) for $X^\sigma$ with now variable $C^\sigma(r)$ and $\alpha(r)$. Then
$$
 \begin{aligned}
 \alpha'&=\tfrac12 h_{kk}, \qquad
 (\rho-V_{0A}X^A)'=h_{kT}+f_0\alpha',\qquad
 \lambda'=-a_k,\\
 (C^\sigma)'&=\frac{(a^\sigma_\alpha)'}{r+d}
    -\frac{[\gamma^{-1}(h_{k\cdot}+V_0\alpha')]^\sigma}{(r+d)^2}.
 \end{aligned} \tag{19}
$$
In particular the unintegrated $\alpha$ cancels from the right side of the last equation. For formal Laurent input with a finite principal part at infinity the right sides are Laurent series. Every integration contributes at most one $\log r$, with no powers higher than one. The logarithmic coefficient of the generator has precisely the residual form (18), since the coefficients of $\log r$ in (17) vanish. The resulting radial-gauge fields can therefore acquire only a single logarithm with rational residual-gauge coefficient. This asserts a property of the solution obtained by transforming the log-free one. It does not impose a boundary condition on new independent physical data.

For example take $a=(r/\Sigma)Y_m(y,w)dr$, with $Y_m=S^{|m|/2}e^{mw}$ and $|m|\ge2$, and prescribe its resulting Maxwell current. All input data have the allowed radial poles and this gauge is Laurent at infinity. Yet $b'_A=-(\partial_A Y_m)/r+O(r^{-3})$ forces a logarithm in radial gauge. Its coefficient is a Maxwell gauge variation. Consequently existence of a Laurent solution in some gauge cannot by itself establish a Laurent radial-gauge potential.

By Section 4, for the same prescribed inputs, **any two radial solutions of the transport equations differ by a rational function**. If there exists a log-free stationary formal solution before gauge fixing, every radial solution therefore has the same coefficient of $\log r$ at infinity, given by the residual gauge variation above. In the two-pole decomposition this constrains only the sum of the residue vectors after multiplication by ${\cal Y}$. A conclusion about each pole separately needs additional information. This is independent of the choice of radial homogeneous data.

## 7. Reproduction and scope of checks

The files are standalone. No manuscript code or private data files are required. For the Wolfram files set the working directory to the folder containing this note and evaluate

```wolfram
one = Get["verify.wl"];
two = Get["coupled.wl"];
{Length[one], Length[two], And @@ Join[Values[one], Values[two]]}
(* {20, 12, True} *)
```

The first file starts from coordinate Christoffels for arbitrary $p_y,p_w,z$, computes (6) and the entire $p,z$ projection of (7), checks the Maxwell current in coordinates, the diagonal pairs and Wronskians, and both signs of all three $p$-to-$z$ primitives. The second uses independent coordinate Christoffels for arbitrary $H_{yy},H_{yw},H_{ww}$. It checks both projections (10), the trace and shape simplifications, the radial trace equation, $T_H$, the mixed particular solution, and the Maxwell particular solution. The mass, Fourier label, radius, angle and spin are symbolic. Residuals are tested by clearing rational denominators with `Cancel[Together[...]]` on the patch $S\Sigma\ne0$. There is no division by $u,c,\Delta$, no frequency expansion and no numerical tolerance.

An independent Python check runs with `python check.py` using SymPy only for exact Gaussian-rational arithmetic. It builds Taylor polynomials for all free angular functions in (9), (12), (14), (15), and (18), substitutes the resulting fields directly into the coordinate all-lowered Riemann tensor and Maxwell equations, and checks the four residual gauge constraints. This covers the contractions and signs in the assembled solution without using the null-frame transport operators as the test oracle. All seven exact cases passed with $M=1$, including both Kerr horizons at $a=3/5$, a stationary-limit surface, $y=0$, the Schwarzschild horizon, $r=0$ away from the equator and a complex radius. These are finite independent checks. The arbitrary-parameter proof is given in Sections 1 through 6.

The lemma uses only the displayed radial subsystem. A zero-input member of its homogeneous family need not solve the other Einstein or Maxwell equations. None of the checks above assert that it does.
