(* Endpoint normalization and radial checks.
   R is the neutral outer radius, a real and |a|<R. h=boost rapidity half-angle,
   real |h|<1. eta=+ or - helicity. Domains stated in HORIZON.md. *)
Module[{R,a,h,b,d,c,s,M,Q,u,sh,Dp,Dm,cs,F,El,Phi,KN,KNp,Y,e,y,x,V,j,g,
        boost,ep,shifts,radial,ar,om,K,L,t1,t2,tt,phi,psi,r,ms,w,sg,check,
        pt,pu,max,du,de,ss,sw,jtot,eq,qh,mk,ph0,local,branch,gr,av,mt,
        f0,f1,aa,del},
 b=(R^2+a^2)/(2R); d=R-b;
 c=(1+h^2)/(1-h^2);s=2h/(1-h^2);M=b c;Q=b s;
 sh=R^2+a^2; ar=(M+d)^2+a^2;
 Dp=(1+c+(1-c)I a/R)/2;Dm=(1+c-(1-c)I a/R)/2;
 cs=Dp Dm;El=(1-c+(1+c)I a/R)/(2Dp);
 Phi=s(1-I a/R)/(2Dp);
 KN=1-2M/(M+d+I a);KNp=Q/(M+d+I a);
 om=a/ar;
 boost=Together/@{c^2-s^2-1,cs-ar/sh,El-KN,Phi-KNp,a/sh/cs-om,
   d/sh/cs-d/ar,sh cs-ar,KNp-Q(M+d)/ar+I om Q,
   Together[KN-(1-2M(M+d)/ar)-2I om M],
   d+2 om M a+Q^2(M+d)/ar-M};
 (* If the two endpoint jumps are fixed, solve for physical charge and total J. *)
 ep=Together/@{-(-Q om)/om-Q,(2om M/(2om)-d-Q^2(M+d)/ar)/(2om)-M a};
 (* Numerical values are not substituted. Check exact Legendre identities below. *)
 radial=Table[
   L=e(e+1); f0=LegendreP[e,x]; f1=LegendreP[e,y];
   pt=(x^2-1)D[f0,x];pu=(x^2-1)^2 D[f0,{x,2}];
   j=(1-y^2)D[f1,y];g=2y j-L(1-y^2)f1;
   Expand/@{D[j,y]+L f1,g-(1-y^2)^2 D[f1,{y,2}],D[g,y]+(L-2)j,
          (x^2-1)D[pt,{x,2}]-L pt,D[pu,x]-(L-2)pt,
          (x^2-1)D[pu,{x,2}]-2x D[pu,x]-(L-2)pu,
          (D[pt,x]/.x->1)-L,(D[pu,{x,2}]/.x->1)-L(L-2),
          j/.y->1,j/.y->-1,g/.y->1,g/.y->-1},
   {e,1,16}];
 (* l=1 odd Maxwell mode reproduces the charge-free Wald field with strength 2. *)
 u=I a;sg=r^2+a^2 y^2;ss=1-y^2;de=r^2-2b r+a^2;
 av[z_]:=-(2 y de+z u ss D[de,r])/(r-z u y);
 aa[z_]:=I (u ss av[z]+z ss ((r+z u y)D[de,r]-de));
 (* phi components have Aphi=i Apsi.  -+++ background in the following comparison. *)
 sw=Together/@{(av[1]-av[-1])/(2I)-(-2b r a ss/sg+2a(-1+2b r/sg)),
      (aa[1]-aa[-1])/(2I)-(ss(r^2+a^2+2b r a^2 ss/sg)-4a^2 b r ss/sg)};
 {boost,ep,Length[Flatten[radial]],DeleteDuplicates[Flatten[radial]],sw}
]

