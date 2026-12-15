(* Exact algebra for stationary ingoing Kerr transport. No packages or external files.
   Run with Get[".../verify.wl"] or wolframscript -file verify.wl. *)
Module[{r,d,y,u,s,n,m,j,sig,g,gi,z,a,h,p,py,pw,b,by,bw,
   v,q,f,rad,l,t,baseT,eF,op,zero,test,checks={},deriv,gl,
   conn,delta,ric,ricPred,lambda,screen,div,es,max,maxPred,ff,
   flux,ell,Y,W,i,k,o,ix=Range[4],ab={3,4},c,ds,x,c0,u0,out},
  zero[expr_] := AllTrue[Flatten[{expr}], (Cancel[Together[#]] === 0)&];
  test[name_, expr_] := AppendTo[checks, name -> zero[expr]];
  sig = r^2 - d^2;
  Do[
    Y = row[[2]];
    op = D[Y,{r,2}] + row[[3]] D[Y,r] + row[[4]] Y;
    W = Det[{Y, D[Y,r]}];
    test[row[[1]], {op, W - row[[5]]}],
    {row, {
       {"screen same", {r-d, (r-d)^2}, -2/(r-d), 2/(r-d)^2, (r-d)^2},
       {"screen trace", {r,r^2+d^2}, -2 r/sig, 2/sig, sig},
       {"mixed", {r, r^4-6 d^2 r^2-3 d^4}/(r+d)^2, -4 d/sig, -2/(r+d)^2, 3 (r-d)^2/(r+d)^2},
       {"scalar", {r,r^2+d^2}/sig, 2 r/sig, -4 d^2/sig^2, 1/sig}
    }}];
  x = ((r+d) c0-u0)/(r-d);
  test["residual gauge", sig D[x,r]+2 d x-u0];
  c = u y; s = 1-y^2; sig = r^2-c^2; j = 2r/sig;
  rad[expr_] := D[expr,r]+j expr;
  n = {1,0,0,u s};
  g = {{1-2 m r/sig,-1,0,-2 m r u s/sig},
       {-1,0,0,-u s}, {0,0,-sig/s,0},
       {-2 m r u s/sig,-u s,0,s (r^2-u^2-2 m r u^2 s/sig)}};
  gi = {{u^2 s,-r^2+u^2,0,-u},
        {-r^2+u^2,-r^2+2 m r+u^2,0,-u}, {0,0,-s,0}, {-u,-u,0,1/s}}/sig;
  test["inverse", g.gi - IdentityMatrix[4]];
  q = DiagonalMatrix[{-s,1/s}]/sig;
  v = {0,-u s};
  f = {{0,-2c},{2c,0}};
  eF = q.f.q;
  test["twist norm", Tr[Transpose[f].eF]+8 c^2/sig^2];
  deriv[expr_, i_, o_] := Switch[i,1,0 expr,2,D[expr,r],3,D[expr,y],4,o expr];
  div[L_,o_] := (D[sig L[[1]],y]+o sig L[[2]])/sig;
  p = {py[r,y],pw[r,y]};
  h = z[r,y] Outer[Times,n,n]+Outer[Times,n,Join[{0,0},p]]+
       Outer[Times,Join[{0,0},p],n];
  (* lambda is the azimuthal number; remove its common exponential. *)
  gl[met_,o_] := Table[(deriv[met[[k,i]],l,o]+deriv[met[[k,l]],i,o]-
                           deriv[met[[i,l]],k,o])/2,{k,ix},{i,ix},{l,ix}];
  conn = Map[Cancel,gi.gl[g,0],{3}];
  delta = Map[Cancel,gi.(gl[h,lambda]-h.conn),{3}];
  test["tracefree connection", Table[Sum[delta[[k,k,l]],{k,ix}],{l,ix}]];
  ric = Table[2 Sum[deriv[delta[[k,2,i]],k,lambda] -
               deriv[delta[[k,2,k]],i,lambda]+
               Sum[conn[[k,k,l]] delta[[l,2,i]]+delta[[k,k,l]] conn[[l,2,i]]
                    -conn[[k,i,l]] delta[[l,2,k]]-delta[[k,i,l]] conn[[l,2,k]],{l,ix}],
                   {k,ix}],{i,ix}];
  test["Ric_kk at fixed screen", ric[[2]]];
  screen = ric[[ab]]-n[[ab]] ric[[1]];
  Do[
     es = {1,o/s}; ds = o c;
     test["Ric_k e ("<>ToString[o]<>")", es.(screen + D[p,{r,2}] -
                            4 ds D[p,r]/sig - 2 p/(r+ds)^2)],
     {o,{-1,1}}];
  t = p.eF; baseT = v.eF;
  ricPred = rad[-D[z[r,y],r]+v.q.D[p,r]] + div[q.D[p,r]+t,lambda]+
            4 c^2 z[r,y]/sig^2+p.(rad[baseT]+div[eF,0])+v.rad[t];
  test["Ric_kv including p", ric[[1]]-ricPred];
  Module[{divs,source,fun,onep,up,vp,rows,sol,res,ii},
    divs[x1_,o1_]:=D[s x1,y]-o1 lambda x1;
    source[x1_,o1_]:=-(divs[D[x1,r],o1]+2 o1 c divs[x1,o1]/sig+
          o1 u s (D[x1,{r,2}]+2 o1 c D[x1,r]/sig))/(2 sig);
    test["Ric_kv compact p forcing",ric[[1]]+rad[D[z[r,y],r]]-
         4 c^2 z[r,y]/sig^2 - Sum[source[p.{1,o/s},o],{o,{-1,1}}]];
    Do[
      d=o c; rows={
       {r,-1/(2 (r+d)^2),1/(r+d)^3},
       {r^4-6d^2 r^2-3d^4,(2d^4-2d^3 r+4 d^2 r^2+d r^3+r^4)/((r-d)(r+d)^2),
          -4 d^2 (d^2+2d r+5 r^2)/((r-d)(r+d)^3)},
       {r^2+d^2,2d r/((r-d)(r+d)^2),(r-d)/(r+d)^3}};
      Do[
        {onep,up,vp}=rows[[ii]];
        sol=-(up divs[fun[y],o]+o u s vp fun[y])/2;
        res=rad[D[sol,r]]-4 c^2 sol/sig^2-source[fun[y] onep/(r+d)^2,o];
        test["p to z ("<>ToString[o]<>","<>ToString[ii]<>")",res],
        {ii,3}],
      {o,{-1,1}}]];
  b = {by[r,y],bw[r,y]};
  ff = a[r,y] n+Join[{0,0},b];
  flux = Table[deriv[ff[[l]],i,lambda]-deriv[ff[[i]],l,lambda],{i,ix},{l,ix}];
  max = -n.Table[Sum[deriv[sig (gi.flux.gi)[[i,k]],i,lambda],{i,ix}]/sig,{k,ix}];
  ell = D[b[[2]],y]-lambda b[[1]];
  maxPred = rad[D[a[r,y],r]-v.q.D[b,r]]-div[q.D[b,r],lambda]+
            (q.v).f.q.D[b,r]+Tr[Transpose[eF].{{0,ell},{-ell,0}}]/2-
            4 c^2 a[r,y]/sig^2;
  test["Maxwell lower k", max-maxPred];
  out = Association[checks];
  Print[out]; out
]
