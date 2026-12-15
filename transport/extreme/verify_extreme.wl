(* Exact checks of EXTREME.md. No packages, no external input. *)
Module[{r,t,x,p,nu,j,n,mu,z,g,h,raw,op,l,k,bk,c,s,h0,a0,q,E0,P0,
    boost,first,second,cd,xi,eta,xi1,eta1,w,mass,a,y,d0,beta,ang,
    tests={},test,rc,field,metric,coords,T,X,Y,Z,U,A,B,Dm,Mm,Kk,
    Vv,Ws,dd,idx,ix,riem,mt,sg,dim,hat,con,lin,phi,vec,delta,
    z0,mu0,invS,iv},
  test[name_,expr_] := AppendTo[tests,name->
       AllTrue[Flatten[{expr}],(Cancel[Together[#]]===0)&]];
  n=nu-j; mu=nu+j; z=2 p+x t;
  g=Exp[-t] t^mu z^n;
  op[fun_] := x^2 D[fun,{x,2}]+(2(j+1)x+2p)D[fun,x]-n(mu+1)fun;
  (* Divide by the integrand where t>0, z nonzero on the selected log branch. *)
  raw=(op[g]+2 p n D[g t/z,t])/g;
  test["total derivative",raw];
  test["indicial",(k-j)(k-j-1)+2(j+1)(k-j)-(l-j)(l+j+1)-(k-l)(k+l+1)];
  test["degree variation",D[(nu-j)(nu+j+1),nu]-(2 nu+1)];
  bk[u_]:=(-1)^(u-l+j-1) Factorial[l-j] Factorial[u-l+j-1]*
       (2 p)^(l-j-u) Factorial[l+j+u]/(Factorial[u]*Factorial[2l]);
  test["tail recurrence",FunctionExpand[bk[k+1]/bk[k]]+
       (k-l+j)(k+l+j+1)/(2 p (k+1))];
  w=x^(-2 (j+1)) Exp[2p/x];
  test["Wronskian",D[w,x]/w+2(j+1)/x+2p/x^2];
  (* Exact flat Cartesian Riemann projections with arbitrary stationary U,W. *)
  coords={T,X,Y,Z}; ix=Range[4];
  U=h[X,Y,Z]; Ws={A[X,Y,Z],B[X,Y,Z],Vv[X,Y,Z]};
  metric=2 U IdentityMatrix[4];
  Do[metric[[1,i+1]]=Ws[[i]];metric[[i+1,1]]=Ws[[i]],{i,3}];
  dd[i_,a_,b_,c_]:=D[metric[[i,a]],coords[[b]],coords[[c]]];
  riem[i_,a_,b_,c_]:=(dd[i,c,a,b]+dd[a,b,i,c]-dd[i,b,a,c]-dd[a,c,i,b])/2;
  Kk={-1,0,0,1}; phi=U; vec=Prepend[Ws,phi];
  field=Table[D[vec[[b]],coords[[i]]]-D[vec[[i]],coords[[b]]],{i,ix},{b,ix}];
  hat=Curl[Ws,{X,Y,Z}];
  Do[
    Mm={0,1,I sg,0};
    Dm[ff_]:=D[ff,X]+I sg D[ff,Y];
    con=Sum[Kk[[i]] Mm[[a]] Kk[[b]] Mm[[c]] riem[i,a,b,c],
       {i,ix},{a,ix},{b,ix},{c,ix}];
    test["flat Weyl "<>ToString[sg],con+2 Dm[Dm[U]]-I sg Dm[Rest[Mm].hat]];
    test["flat Maxwell "<>ToString[sg],Kk.field.Mm-Dm[phi]+I sg Rest[Mm].hat],
    {sg,{-1,1}}];
  (* Rational boost parameter q, c^2-s^2=1. *)
  c=(q+1/q)/2; s=(q-1/q)/2; a0=(1-c)/2; h0=(1+c)/2;
  boost[e_,v_,b_]:=Module[{d=h0+a0 e+b v},
      {(a0+h0 e-b v)/d,(b(1-e)/2+c v)/d,d}];
  first=boost[E0,P0,s];second=boost[first[[1]],first[[2]],-s];
  test["inverse Ernst and denominator",second-{E0,P0,1/first[[3]]}];
  test["background denominator",(h0+a0 (1-2r/(r+x+I a y)))-(c r+x+I a y)/(r+x+I a y)];
  (* Generator K+omega Phi becomes K+omega' Phi after normalization. *)
  beta=(1-(mass^2+a^2 y^2)/(r^2+a^2 y^2)) (1-a (1-y^2) a/(r^2+a^2));
  test["generator orientation",1-beta-(mass^2+a^2)/(r^2+a^2)];
  test["generator rotation",a/(r^2+a^2)/(1-beta)-a/(mass^2+a^2)];
  Association[tests]
]
