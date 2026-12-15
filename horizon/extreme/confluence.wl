(* Stationary resonant solution. d>=0, real p0=a m !=0, p=i p0.
   x=r-M, X=x-d outside the outer horizon. Principal powers. *)
Module[{op,ode,cc,res0,sig,xi,nu,t,x,r,u,n,p,c,ell,d,h,j,l,m,k,L,a,b,fs,norm,
        fco,tail,ext,ratio,trans,den,terms,chk,zero,num,check,eq,fx,fv,ke,fz,
        nev,inuc,lead,X,st,v,f,g,s,y,trunc,w,qp,q0,slim,qn,free,slope,coeff,rf,kk,
        corr,ss,prod,fp,unit,inner,curr,as,expansion},
 n=nu-j; w=2p+x t;
 (* The integral has zero endpoints after one integration by parts. *)
 op[q_]:=x^2 D[q,{x,2}]+(2(j+1)x+2p)D[q,x]-n(n+2j+1)q;
 res0=FullSimplify[op[w^n]/(n w^(n-2))+2p(t(n-1)x+(nu+j+1-t)w),
    Assumptions->x>0&&t>0&&Im[p]!=0&&nu>j>0];
 (* Taylor recurrence after k derivatives, k>ell-j. *)
 tail[l_,j_,k_,p_,d_]:=(-1)^(k-l+j-1) Factorial[l-j] Factorial[k-l+j-1] Factorial[k+l+j]/
    (Factorial[k] Factorial[2l] 2^(k-l+j) Product[p+d ss,{ss,l+1,k+j}]);
 fco[l_,j_,k_,p_,d_]:=If[k>l-j,0,2^(l-j-k) Binomial[l-j,k] Factorial[l+j+k]/Factorial[2l]
    Product[p+d ss,{ss,k+j+1,l}]];
 ratio[l_,j_,k_]:=-(k-l+j)(k+l+j+1)/(2(k+1)(p+(k+j+1)d));
 trans=Flatten[Table[{
    Table[Cancel[((k-l+j)(k+l+j+1)fco[l,j,k,p,d]+2(k+1)(p+(k+j+1)d) fco[l,j,k+1,p,d])],{k,0,l-j}],
    Cancel[tail[l,j,l-j+1,p,d]-(2l+1)/(2(l-j+1)(p+(l+1)d))],
    Table[Cancel[tail[l,j,k+1,p,d]/tail[l,j,k,p,d]-ratio[l,j,k]],{k,l-j+1,l-j+6}]},
    {j,1,2},{l,2,9}]];
 (* Independent extremal Taylor coefficients from differentiating the integral. *)
 terms=Flatten[Table[With[{co=Expand[Product[nu-j-ss,{ss,0,k-1}]]},
   Cancel[((D[co,nu]/.nu->l) (2p)^(l-j-k)Factorial[l+j+k]/(Factorial[k]Factorial[2l]))-tail[l,j,k,p,0]]],
   {j,1,2},{l,2,9},{k,l-j+1,l-j+8}]];
 (* Check operator acting on integer polynomials even at d=0. *)
 eq=Flatten[Table[With[{v=Sum[fco[l,j,k,p,d]X^k,{k,0,l-j}]},
   Expand[X(X+2d)D[v,{X,2}]+2((j+1)(X+d)+p)D[v,X]-(l-j)(l+j+1)v]],
   {j,1,2},{l,2,11}]];
 <|"Laplace identity"->res0,"Radial recurrence"->{Length[trans],Count[trans,0]},
   "Extremal coefficients"->{Length[terms],Count[terms,0]},"Polynomials"->{Length[eq],Count[eq,0]},
   "Pass"->AllTrue[Join[{res0},trans,terms,eq],#===0&]|>]
