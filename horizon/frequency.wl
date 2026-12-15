Module[{M,Q,a,m,ell,la,eps,r,x,L,t,AA,BB,b2,del,v,R1,F,phi,p,n,j,c,g,
  ang,angmean,thr,angular,source,check,rhs,tildek,ode,c1,c2,coeff,rest,
  np,signB,Hp,Dk,Hnp,alpha,scale,slope,commutator,spin,rad,angle,probe,
  bmat,clear,fold,lambda2,dc1,dc2,w0,w1,ls,W,Y,s1,s2,s3,evec,pau,eta},
 b2=M^2-Q^2;r=x+M;del=x^2-b2+a^2;t=3M/(2Q);AA=(M^2+Q^2)/b2;BB=2M Q/b2;
 p=I a m;L=ell(ell+1);lambda2=t^2+L-2;
 angmean=-2AA+Sum[(1+eta t/la)/2 (-3AA+2t BB+eta AA)(-(3+eta)/(2L)),{eta,{-1,1}}]+BB(2/L-1)/la;
 angular=-2AA-(9+AA)/(2L)-((3+3AA)t/(2L)+BB(1-2/L))/la;
 R1=I t+I eps*2v Q(M*r-Q^2)/b2;
 tildek=p-v(r^2+a^2+2 Q^2 del/b2);
 (* v=i omega, p=i a m, hence a m omega = -v p. *)
 ode=del F''[x]+((1-3eps) D[del,x]/2+2tildek-del D[R1,x]/(R1+I eps la)) F'[x]-(R1^2+la^2-v p angular)F[x];
 source=(2(r^2+a^2+2 Q^2 del/b2)+eps BB del/(t+eps la))F'[x]-(6eps M(M x+b2)/b2+p angular)F[x];
 check=Factor[(D[ode,v]/.v->0)+source];
 n=ell+(1+3eps)/2;j=ell-n;
 (* r=x+M. Strict Laurent residue with unit leading test x^(j-1-ell). *)
 c1=p n/ell; c2=-p(n+1)/(ell+1);
 rhs=Cancel[Expand[(source/.{F[x]->1+c1/x,F'[x]->n/x+(n-1)c1/x^2})]];
 coeff=Factor[SeriesCoefficient[(1+c2/x)*rhs,{x,Infinity,0}]-2M(2ell+1)];
 rest=Table[Factor[PolynomialRemainder[Numerator[Together[coeff/.eps->sg]],la^2-lambda2,la]],{sg,{-1,1}}];
 bmat={{M,Q},{Q,M}}/Sqrt[b2]; alpha=(ell-1)/(ell+2);
 Hp=bmat.DiagonalMatrix[{1,-alpha}].Inverse[bmat];
 Dk[k_]:={{Sqrt[(ell-1)(ell+2)],0},{k-1,3M/Q}};
 Hnp=DiagonalMatrix[{1,-alpha}]+(2ell+1)Q^2/(3 b2){{1,-Sqrt[alpha]},{-Sqrt[alpha],alpha}};
 np=FullSimplify[Dk[-ell-1].Hp.Inverse[Dk[ell]]-Hnp,Assumptions->ell>=2&&M>Abs[Q]&&Q!=0&&Element[{ell,M,Q},Reals]];
 {Factor[angmean-angular],check,rest,np}
]
