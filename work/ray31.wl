(* Input jets verified by check.py, ordinary fields in the
   physical electromagnetic basis (V,Im zeta). m denotes the TEST harmonic.
   Growth values already use third mixed derivatives, including all 3! terms. *)
Module[{ch,u,alpha,alow,incident,h,pk,flux,mu,upper,lower,pol,root,
        weighted,ss,k0,c0,ratio,rr,Hodd,partial,qs,ward,
        exact,uu,derivative,full,dv,ret,opened,growth,zeroAtRoot,passed,step,ratioRaw,rawDerivative,rawWork,rawTest},
 u=I ch;
 pol=1+(100 ch^2-4553 ch^4)/288;
 alpha=-291392 u^4/1126125-256 u^2/45045+2048/125125;
 alow={-1673216 u^6/3031875 +524032 u^4/1010625-1958912 u^2/27286875,
        (139264 u^5/165375-155648 u^3/218295+4096 u/121275)/I,
         678592 u^4/225225 -1697536 u^2/675675 +6144/25025};
 incident={-8 ch^2/25,8 ch/15,1};
 h[l_]:=-4^l (l+1)! (l-1)! (l!)^2/((2l+1)! (2l)!);
 pk[l_,m_]:=Product[1+(m^2/k^2-1)ch^2,{k,1,l}];
 flux[l_,m_]:=-u m h[l] pk[l,m];
 mu={2,2/3,16/75};
 upper=Factor[-16/5 flux[3,-3]alpha];
 lower=Table[Factor[-mu[[l]]incident[[l]]flux[l,1]alow[[l]]],{l,3}];
 ward=Expand[upper+3Total[lower]];
 root=Sqrt[(50+Sqrt[50^2+4553*288])/4553];
 k0=h[3](alpha/.ch->0)/6;
 c0=-6(16/5)k0;
 ratio=Together[(1+1/ss (3ss+ss^3)/(1+3ss^2))/4-(1+ss^2)/(1+3ss^2)];
 (* Cbar_odd on the real-axis zero. The common harmonic-independent term
    cancels by the quartic ward identity, leaving this rational function. *)
 Hodd[l_]:=HarmonicNumber[l-1]+HarmonicNumber[l+1]-2HarmonicNumber[2l+1]-
     2HarmonicNumber[2l]+Sum[2k(1-ch^2)/(k^2(1-ch^2)+ch^2),{k,1,l}];
 partial=Factor[-3/4 Sum[lower[[l]] Hodd[l],{l,1,3}]/I];
 rr=PolynomialRemainder[Numerator[Together[partial]],288pol,ch];
 qs=Together[PolynomialGCD[rr,288pol,ch]];
 weighted=FullSimplify[partial/.ch->root];
 exact=FullSimplify[upper/.ch->root];
 (* Cross-check the complex connection using the independent digamma
    formula in the stated scheme. Use R/M = 1 and R/M = 3. *)
 uu=N[root,72];
 dv=Sqrt[1-uu^2];
 ret[l_,m_,lengthRef_]:=Module[{p=-I m uu/dv},
   1/p-2Log[2dv/lengthRef]-HarmonicNumber[l-1]-HarmonicNumber[l+1]+2HarmonicNumber[2l+1]+
   2HarmonicNumber[2l]-2(EulerGamma+PolyGamma[0,1+p])-Sum[2k/(k^2-p^2),{k,1,l}]];
 full[lengthRef_]:=3/4 Sum[(lower[[l]]/.ch->uu)ret[l,1,lengthRef],{l,1,3}];
 opened=Table[TrueQ[Abs[full[length]-I N[weighted,60]]<10^-48],{length,{1,3}}];

 (* Differentiate the original Gamma ratio numerically at fixed actual
    angular harmonics. The output of the crossed test has m=-1. *)
 step=10^(-32);
 ratioRaw[nn_]:=Module[{pp=-I root/Sqrt[1-root^2]},
   (2Sqrt[1-root^2])^(2nn+1)Gamma[-2nn-1] Gamma[nn+2] Gamma[nn+1+pp]/
     (Gamma[2nn+1] Gamma[1-nn] Gamma[pp-nn])];
 rawDerivative[ll_]:=(N[ratioRaw[ll+step],100]-N[ratioRaw[ll-step],100])/(2step);
 rawWork=3/4 Sum[N[(lower[[l]]/flux[l,1])/.ch->root,82] rawDerivative[l],{l,1,3}];
 rawTest=TrueQ[Abs[rawWork-I N[weighted,60]]<10^-48];
 derivative=N[D[pol,ch]/.ch->root,18];
 growth=Expand[alpha-6(1024/375375)pol];
 zeroAtRoot=FullSimplify[pol/.ch->root];
 passed=TrueQ[{growth,ward,zeroAtRoot,exact,ratio}===ConstantArray[0,5] &&
      h[3]==-16/525 && k0==-16384/197071875 && c0==524288/328453125 &&
      FreeQ[qs,ch] && qs!=0 && 0<root<1 && derivative<0 && N[weighted,24]>0 &&
      And@@opened && rawTest];
 <|"Passed"->passed,"growth and quartic sum residuals"->{growth,ward},
   "static h31,k0,C0"->{h[3],k0,c0},"root check"->zeroAtRoot,
   "chi*"->N[root,22],"ratio test"->ratio,
   "direct and lower F at chi*"->Prepend[N[lower/.ch->root,14],exact],
   "derivative of node polynomial"->derivative, "two digamma checks"->opened,
   "Gamma-ratio derivative at unit length"->rawTest,
   "quadrature rational gcd"->qs,"quadrature at root"->N[weighted,22],
   "normalized quadrature"->N[weighted/c0,15]|>
]
