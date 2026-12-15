(* All physical roots for an arbitrary (3,1) pair. x = (a/b)^2, q = Q/M.
   A second proof uses the critical ideal, independently of the Descartes count. *)
Module[{f,g,w,x,q,t,p,r,jac,gb,aa,rr,crit,N0,cn,
        h,u,y,rows,z0,eqs,root,nd,cert,conds,be,nod},
 f=160875 q^2 w^2 x^2-66170 q w x^2+2600 q w x-62927 x^2+13892 x+1920
     -156240 w^2 x^2+203910 w^2 x+5880 w^2;
 g=32175 q^2 w^2 x^2+2080 q w x^2+5265 q w^3 x^2-1300 q w^3 x
     -4553 x^2+100x+288-24216 w^2 x^2+33856 w^2 x+960 w^2;
 (* f and g are the transverse two-polynomial system with A/B=w.
    w=0 is a separate root of w f=0, g=0. *)
 z0=(50+2 Sqrt[328441])/4553;
 jac=Det[D[{f,g},{{w,x}}]];
 gb=GroebnerBasis[{f,g,jac},{w,x,q},MonomialOrder->Lexicographic];
 crit=Reduce[gb[[1]]==0 && gb[[2]]==0 && 0<=q<=1 && 0<=x<=1,{q,x},Reals];
 conds=0<=q<=1 && 0<=x<=1;
 N0=Solve[Evaluate[{f==0,g==0,0<=x<=1}/.q->0],{w,x},Reals];
 aa=Coefficient[f,w,2];
 rr=Cancel[aa^2 PolynomialRemainder[g,f,w]];
 cn=Reduce[conds && Discriminant[f,w]<0 && Coefficient[rr,w,0]==0 &&
        Coefficient[rr,w,1]==0,{x,q},Reals];
 (* Descartes signs with q^2=t, t=u/(1+u), x=y/(1+y). *)
 p=Expand[Cancel[Resultant[f,g,w]/(3x-4)]/.q->Sqrt[t]];
 r=Cancel[(1+y)^9 (1+u)^3 (p/.{x->y/(1+y),t->u/(1+u)})];
 rows=Sign[CoefficientList[r,{y,u}]];
 be=Table[Sign[CoefficientList[Cancel[(1+y)^9 (Coefficient[p,t,h]/.
      x->(384+385y)/(1000(1+y)))],y]],{h,1,3}];
 (* Physical pure electric drive w=-q, q>0. *)
 eqs=(Expand[#/.w->-q/.q->Sqrt[t]]& /@ {f,g});
 root=Solve[eqs[[1]]==0 && eqs[[2]]==0 && 0<t<1 && 0<x<1,{x,t},Reals];
 nd=Det[D[eqs,{{t,x}}]];
 nod=Reduce[nd==0&&eqs[[1]]==0&&eqs[[2]]==0&&0<t<1&&0<x<1,{t,x},Reals];
 cert={Expand[g/.{w->0,x->z0}]===0,Resultant[f/.w->0,g/.w->0,x]!=0,
     Reduce[conds && aa<=0,{x,q},Reals]===False,
     Reduce[conds && (f/.w->1)==0,{x,q},Reals]===False,
     Reduce[conds && (f/.w->-1)==0,{x,q},Reals]===False,
     CountRoots[Resultant[f/.x->1,g/.x->1,w],{q,0,1}]==0,
     Reduce[0<=q<=1 && (f/.x->0)==0,{q,w},Reals]===False,
     crit===False,cn===False,Length[N0]==2,
     rows==Join[ConstantArray[-1,{6,4}],{{1,1,1,1},{-1,1,1,1},{-1,-1,-1,1},{-1,-1,-1,-1}}],
     (Coefficient[r,y,7]/.u->1)>0, (Coefficient[r,y,8]/.u->1)<0,
     be==ConstantArray[1,{3,10}],Length[root]==1,nod===False};
 <|"Exact tests"->cert, "Pass"->And@@cert,
   "Kerr mixed roots (w,s)"->N[({w,Sqrt[x]}/.N0),18],
   "Pure electric (q,s,chi)"->N[({Sqrt[t],Sqrt[x],Sqrt[(1-t)x]}/.First[root]),24]|>]
