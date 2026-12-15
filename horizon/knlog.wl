(* Angular/radial consistency of the separated KN problem and inertial log map.
   q below is the geometrized charge Q, b2=M^2-Q^2,
   t0=3M/(2Q), L=l(l+1), la a signed angular eigenvalue,
   eps = +/-1 radiative system, NOT the charge sign.
   q != 0, M>|q|, l integer >=2, a^2+q^2<M^2.
   No extension across the singular angular basis at q=0 is required. *)
Module[{mass,charge,t0,ac,bc,ell,ell2,b2,la,lam2,eps,g,dld,top,
    next,shift,diff,rres,pre,ang,eta,x,sg,n,A,B,k,nextU,kk,
    a,m,r,df,od,dd,rhs,coef,arr,c6,c7,rr,h,fr,bv,H,gm,ns,check,
    kel,mu,static,v,u,c0,Pe,derivative,scale,expr,tab,idx,tcoef,image},
 b2=mass^2-charge^2;t0=3mass/(2charge);
 ac=(mass^2+charge^2)/b2;bc=2mass charge/b2;ell2=ell(ell+1);
 lam2=t0^2+ell2-2;
 (* Mean sigma1=t0/la. a*omega derivative divided by m. *)
 dld=-2ac-(9+ac)/(2ell2)-((3+3ac)t0/(2ell2)+bc(1-2/ell2))/la;
 (* sigma1 cos angle contributions and off-diagonal sin angle *)
 ang=-2ac +Sum[(1+eta t0/la)/2 (3+eta ac) (-(3+eta)/(2ell2)),{eta,{-1,1}}]+bc (2/ell2-1)/la;
 (* Polynomial resonant projection in the two sectors. *)
 n=ell+(1+3eps)/2;
 A=2ac+eps*bc/(t0+eps*la);B=6eps mass^2/b2;
 top=A*n-B;
 next=4mass n-6eps mass+g*((A(n-1)-B)*n/ell-dld);
 diff=next-g*(n+1)/(ell+1)*top-2mass (2ell+1);
 rres=Table[Factor[PolynomialRemainder[Numerator[Together[diff/.eps->sg]],la^2-lam2,la]],{sg,{-1,1}}];
 (* Independent exact Kerr l=2 near-zone recursion. *)
 dd=r^2-2mass r+a^2;
 coef=Array[rr,5];
 df=5/3+Sum[coef[[idx]] r^-idx,{idx,5}]+(c6+c7 Log[r])r^-6;
 od=Expand[dd D[df,r]+(3D[dd,r]+2I a m)df-10r-(10/3)I a m];
 rhs=First[Solve[Table[Coefficient[od,r,-idx]==0,{idx,0,5}],Join[coef,{c7}]]];
 kel=-2I a m/15 Product[j^2 (mass^2-a^2)+a^2 m^2,{j,1,2}];
 check=Factor[(-c7/5/.rhs)+4mass kel];
 bv={{mass,charge},{charge,mass}}/Sqrt[b2];
 H=Map[Factor,bv.DiagonalMatrix[{1,-1/4}].Inverse[bv],{2}];
 static= -16 I a b2 (b2+3a^2)/15 H;
 fr=Map[Factor,4 mass I (4a) static,{2}];
 c0=Factor[fr[[1,1]]/(-48 a^2 mass^5)];
 {Factor[ang-dld],rres,check, H,fr,c0,Factor[c0/.charge->0], Factor[c0/.{charge->0,a->0}]}
]
