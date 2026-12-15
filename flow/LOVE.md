# Spin and charge dependence of the cubic Love coefficients

## Convention

Use $G=c=1$, $M>0$, $q=Q/M$, $\chi=a/M$, $a=J/M$, $b=\sqrt{M^2-Q^2}$, $d=\sqrt{b^2-a^2}$, $s=a/b$. Modes have phase $e^{im\phi-i\omega t}$. A solid harmonic is $\varrho^\ell H_{\ell m}(\cos\theta)e^{im\phi}$, where $H_{\ell m}=(1-y^2)^{|m|/2}$ times the monic polynomial proportional to the $|m|$th derivative of the Legendre polynomial of degree $\ell$. The two weak-field potentials are $U=\delta g_{tt}/2$, $V=-\delta A_t$ in signature $-+++$. The formulas use the coefficient of the specified product of complex applied amplitudes. For $L=\ell_1+\ell_2+\ell_3$ the log and finite **responses** have units $M^{L+\ell+1}$. All displayed reduced coefficients divide out this power. An applied logarithm has units $M^{L-\ell}$.

Put $h_{\ell j}=(-1)^j4^\ell(\ell+j)!(\ell-j)!(\ell!)^2/[(2\ell+1)!(2\ell)!]$ for absolute spin $j=2,1$. The static absorptive coefficient of the neutral seed is $K_j=-iam h_{\ell j}\prod_{k=1}^\ell [d^2+(ma/k)^2]$. Its counterpart in the charged potential basis is obtained with the boost $B=b^{-1}\bigl(\begin{smallmatrix}M&Q\\Q&M\end{smallmatrix}\bigr)$. The first applied logarithm $\boldsymbol\alpha$, after projection to the separated channels, determines the decay log $\boldsymbol\beta$ and the finite in-phase resonant response $\boldsymbol k^\parallel$,
$$
 \boldsymbol\beta=-2B\,{\rm diag}(K_2,K_1)B^{-1}\boldsymbol\alpha,
 \qquad
 \boldsymbol k^\parallel=\frac{\pi}{2i}\coth\!\left(\frac{\pi m a}{d}\right)\boldsymbol\beta.
$$
This equation uses dimensional amplitudes throughout. For a complex input the in-phase projection is made on the kernel first. The definition and the finite subtractions are given in the [work note](../work/WORK.md). The log coefficient is obtained by removing the full future-regular wave with applied coefficient $\boldsymbol\alpha$. The finite coefficient removes the meromorphic particular solution and the two continued reference branches with the connection coefficient held fixed. This gives the resonant part of a nonlinear Love number. It reduces to the static connection in [Zhang, Sec. S8](https://arxiv.org/abs/2612.01349) and [Parra-Martinez and Podo](https://arxiv.org/abs/2612.04246). The distinction from an unprocessed coefficient of an inverse power is important already in the exact neutral solution.

## Two mass quadrupoles and a degree-six tide

Use only the gravitational components of $Y_{22},Y_{62}$ and select the product of the first amplitude squared times the second. Resolve the output at $\ell=m=6$. The need for the full lower-multipole dictionary is visible even at $Q=0$. With both numbers normalized by the same static value $\alpha_0=-53888/8423415$, the separated and Cartesian **growing** logarithms obey
$$
 \frac{\alpha_{\rm sep}}{\alpha_0}=1-\frac{731621}{8841}\chi^2,\qquad
 \frac{\alpha_{\rm Cart}}{\alpha_0}=1+\frac{9251}{842}\chi^2 .
$$
A higher angular harmonic also contributes to the Cartesian coefficient. The *decay* is read after removing the complete responses to the induced growing waves of degrees eight, seven and six. Only the degree-six decay can start at $r^{-7}$ for $m=6$. Thus both the log of the mass response and its resonant in-phase coefficient change sign at $\chi=\sqrt{8841/731621}=0.109927819609\ldots$. The growing Cartesian coefficient keeps its sign. The static response from the previous RN calculation is $k_0=h_{62}\alpha_0=-55181312/12521280046275$.

For signed charge let $t=q^2$ and
$$
 \begin{array}{ll}
 A_g=70728+205786t+67515t^2, & B_g=5852968+523864t-659120t^2,\\
 A_e=8554+11683t,             & B_e=453024-116688t.
 \end{array}
$$
The two reduced coefficients have the same vector factor
$$
 \begin{split}
 \mathbf T&=16 h_{62}
 \prod_{k=1}^{5}\left[1-q^2+\left(\frac{36}{k^2}-1\right)\chi^2\right]
 \begin{pmatrix}
 [B_g\chi^2-A_g(1-t)]/176891715\\
 q[B_e\chi^2-A_e(1-t)]/10405395
 \end{pmatrix},\\
 \boldsymbol\beta&=12i\chi\,\mathbf T,\qquad
 \boldsymbol k^\parallel=6\pi\chi\,\coth(6\pi a/d)\,\mathbf T.
 \end{split}
$$
For $0<|q|<1$ the two nontrivial zeros are at $s_g^2=A_g/B_g$ and $s_e^2=A_e/B_e$. Direct expansion gives
$$
 B_g A_e-A_g B_e=3080(1-t)(5852210+1919895t-57692t^2)>0 .
$$
All factors are positive where needed, and $0<s_g<s_e<1$ for positive spin. At $q=0$ the electric output is identically zero, so $s_e(0)$ is the limiting value of a curve. At $|q|\to1$ both fractions squared tend to $413/6864$. The curves describe subextremal holes even though the static extremal endpoint has a separate normalization.

### How the direct calculation makes the conversion

In [physical/](physical/) write $u=ia/M$ and strip the oblate angular factor $(1-y^2)^{m/2}$. At each order the solver imposes all component equations. The radial powers for the mixed input are $10,9,8,7,6$. When the flat indicial matrix has a kernel the derivative of the matrix supplies a log column. Every already generated log and its ordinary derivative are retained at the following powers. The source in the 3D Ernst calculation is generated independently.

Write $g_L,e_L$ for the actual induced Cartesian gravitational and electromagnetic amplitudes multiplying $\ln r$ at each of the three nonvanishing powers. Degree seven denotes the imaginary part of the complex potential with the factor of $i$ included. Put $G_L=g_L-q e_L$ and $E_L=e_L-qg_L$. The two separated seed growth amplitudes times $b/M$ are
$$
 G=G_6+\frac{2u}{7}G_7+\frac{2u^2}{15}G_8,\qquad
 E=E_6+\frac{u}{7}E_7+\frac{2u^2}{25}E_8.
$$
These mixing constants follow from the [linear BRIDGE projections](../bridge/PROJECTORS.md) on unit solid multipoles. No positive power of the seed mass can contribute to a change in angular rank equal to the radial deficit. See [the frame argument](../axis/FRAME.md). The two components in the formula for $\mathbf T$, including the factor 16 but before $h_{62}$ and the product, are $G-5qE/8$ and $qG-5E/8$. The signs of the two effects can therefore be followed without any fit in spin or charge.

## A single octupole on an uncharged rotating hole

Take three copies of the same monic $31$ solid harmonic and extract the $33$ response. Use either the mass potential alone or the electric potential alone. In the latter case the first-order gravitational perturbation is zero and the second-order metric is determined by the Maxwell stress. Removing that stress would remove the very interaction being measured. With $P=(1+8\chi^2)(1+5\chi^2/4)$ one finds
$$
 \beta=6i\chi P f(\chi) k_0,\qquad
 k^\parallel=3\pi\chi\,\coth(3\pi a/d)\,P f(\chi)\, k_0 ,
$$
where the static constants and the new growth ratios are
$$
 \begin{array}{c|cc}
 & k_0 & f(\chi)\\ \hline
 U & 2048/2413125 & (1-3\chi^2/4)(1+248\chi^2/7)\\
 V & -16384/197071875 & (288+100\chi^2-4553\chi^4)/288 .
 \end{array}
$$
The gravitational $k_0$ is the octupolar coefficient of [Bucciotti et al.](https://arxiv.org/abs/2611.25059) in monic normalization. The gravitational input follows the center accelerated by the spin-induced quadrupole. It includes the corresponding dipole. The Maxwell coefficient has an interior zero at $\chi=\sqrt{2(25+\sqrt{328441})/4553}$. See [the full field calculation](../four_dimensions/BASIS.md), [the force and precession conventions](../low_modes/BASIS.md) and [the Maxwell reciprocity test](../work/MAXWELL31.md).

## Which amplitudes are unchanged by spin?

For a measured degree $\ell=L-2$ the entire leading applied coefficient at fixed M and Q is spin independent. Its mass-independent part is a flat polynomial solution without a log. A cubic growth is even in the neutral seed mass, so at radial deficit two it is proportional to $b^2$. The resulting response at any allowed azimuth obeys
$$
 \boldsymbol\beta=2ims\,\mathscr P_{\ell m}(s)\,\boldsymbol k_0,\qquad
 \boldsymbol k^\parallel=\pi ms\coth(\pi ma/d)\mathscr P_{\ell m}(s)\,\boldsymbol k_0,\qquad
 \mathscr P_{\ell m}=\prod_{j=1}^{\ell}\left[1+(m^2/j^2-1)s^2\right].
$$
Here $\boldsymbol k_0$ is the static coefficient for the same external amplitudes at the same mass and charge. Both factors multiply the entire vector, including mixed channels. This explains why [the 2246 charge crossings](../cubic/DERIVATION.md) persist at every allowed spin. For $\ell<L-2$ the additional spin dependence in the applied logarithm is essential, as the two cases above demonstrate.
