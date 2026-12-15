(* Load after verify.wl, or alone. No package dependencies.
   This file starts from coordinate Christoffels for a fully arbitrary screen H. *)
Module[{r,y,u,m,ell,s,c,sig,j,n,g,gi,hh,hw,ww,h,h2,eps,kk,sc,
   ix=Range[4],ab={3,4},deriv,gl,conn,delta,ric,f,checks={},test,out,
   aa,bb,ee,gg,tr,sh,ang,a0,b0,z0,rad,i,k,l,o,d,ts,ks,es,px},
  test[name_,expr_]:=AppendTo[checks,name->AllTrue[Flatten[{expr}],(Cancel[Together[#]]===0)&]];
  c=u y; s=1-y^2; sig=r^2-c^2; j=2r/sig; n={1,0,0,u s};
  f=1-2 m r/sig;
  g={{f,-1,0,-2 m r u s/sig}, {-1,0,0,-u s}, {0,0,-sig/s,0},
     {-2 m r u s/sig,-u s,0,s (r^2-u^2-2 m r u^2 s/sig)}};
  gi={{u^2 s,-r^2+u^2,0,-u},{-r^2+u^2,-r^2+2 m r+u^2,0,-u},
        {0,0,-s,0},{-u,-u,0,1/s}}/sig;
  h2={{hh[r,y],hw[r,y]},{hw[r,y],ww[r,y]}};
  h=ArrayPad[h2,{{2,0},{2,0}}];
  deriv[expr_,i_,o_]:=Switch[i,1,0 expr,2,D[expr,r],3,D[expr,y],4,o expr];
  gl[met_,o_]:=Table[(deriv[met[[k,i]],l,o]+deriv[met[[k,l]],i,o]-
                           deriv[met[[i,l]],k,o])/2,{k,ix},{i,ix},{l,ix}];
  conn=Map[Cancel,gi.gl[g,0],{3}];
  delta=Map[Cancel,gi.(gl[h,ell]-h.conn),{3}];
  ric=Table[2 Sum[deriv[delta[[k,2,i]],k,ell] -
               deriv[delta[[k,2,k]],i,ell]+
               Sum[conn[[k,k,l]] delta[[l,2,i]]+delta[[k,k,l]] conn[[l,2,i]]
                    -conn[[k,i,l]] delta[[l,2,k]]-delta[[k,i,l]] conn[[l,2,k]],{l,ix}],
                   {k,ix}],{i,ix}];
  sc=ric[[ab]]-n[[ab]] ric[[1]];
  eps=Tr[gi[[ab,ab]].h2]/2;
  rad[x_]:=D[x,{r,2}]+j D[x,r]-4 c^2 x/sig^2;
  ang[x_,o_]:=D[x,y]+o ell x/s;
  test["arbitrary H to Ric_kT",ric[[1]]+D[f,r] D[eps,r]+8 c^2 (f-1) eps/sig^2];
  test["arbitrary H to Ric_kk",ric[[2]]+2 rad[eps]];
  tr[x_,o_]:= -o u (D[x,{r,2}]+2 j D[x,r]) - ang[D[x,r],o]+
      8 o u c^2 x/sig^2-2 o u x/(r-o c)^2 + 2 c u D[x,r]/sig -
      2 o c ang[x,o]/sig;
  sh[x_,o_]:= -o u s (D[x,{r,2}]+j D[x,r])/2 -s ang[D[x,r],-o]/2 -
      D[s,y] D[x,r]+o u s x/(r+o c)^2+c u s D[x,r]/sig;
  a0=aa[y]; b0=bb[y];
  ts=((r^2+c^2) ee[y]+r gg[y])/sig;
  z0=m (4 c^2 r ee[y]+(r^2+c^2)gg[y])/sig^2;
  test["trace to z",rad[z0]+D[f,r] D[ts,r]+8 c^2 (f-1) ts/sig^2];
  Do[
     d=o c; es={1,o/s};
     kk=es.h2.es/sig;
     test["arbitrary H to Ric_k e ("<>ToString[o]<>")",es.sc-tr[eps,o]-sh[kk,o]];
     ks=a0+b0/(r+d);
     test["homogeneous trace reduction ("<>ToString[o]<>")",
        tr[ts,o]-ang[gg[y]-2 d ee[y],o]/(r+d)^2];
     test["homogeneous shape reduction ("<>ToString[o]<>")",
        sh[ks,o]-(o u s a0+s ang[b0,-o]/2+D[s,y] b0)/(r+d)^2];
     px=-(r^2+c^2)/(2 (r+d)^2);
     test["shape to p ("<>ToString[o]<>")",
        D[px,{r,2}]-4 d D[px,r]/sig-2 px/(r+d)^2-1/(r+d)^2],
     {o,{-1,1}}];
  test["Maxwell b to A",rad[-c/sig]+2 c/sig^2];
  out=Association[checks]; Print[out]; out
]
