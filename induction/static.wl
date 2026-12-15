(* Exact checks of STATIC.md. No input files or packages. *)
Module[{linear, endpoints, v1, v2},

  (* Arbitrary Fourier weight, angular eigenvalue and radial functions.
     A missing azimuthal phase is differentiated as i m. *)
  linear = Module[
    {x,y,z,w,t,m,l,Y,h,K,s,p,c,e,q,g,gu,xx,idx,ab,dx,gam,gradY,ax,
     b,dc,ric,axD,hess,radial,angular,ode,cl,eqE,eqP,eqC,eqK,rule},
    w = x^2-1; t = 1-y^2;
    xx = {x,y,z}; idx = Range[3]; ab = {2,3};
    q = DiagonalMatrix[{1/t,t}];
    g = DiagonalMatrix[{1,w/t,w t}]; gu = Inverse[g];
    dx[f_,j_] := If[j==3,I m f,D[f,xx[[j]]]];
    gam = Table[
      Sum[gu[[i,k]] (D[g[[a,k]],xx[[j]]] + D[g[[j,k]],xx[[a]]]
        - D[g[[j,a]],xx[[k]]])/2,{k,idx}],{i,idx},{j,idx},{a,idx}];

    gradY = {Y'[y],I m Y[y]};
    ax = {I m Y[y]/t,-t Y'[y]};
    b = {{h[x]Y[y],w s[x]ax[[1]],w s[x]ax[[2]]},
         {w s[x]ax[[1]],w K[x]Y[y]/t,0},
         {w s[x]ax[[2]],0,w K[x]Y[y]t}};
    dc = Table[
      Sum[gu[[i,k]] ((dx[b[[a,k]],j]+dx[b[[j,k]],a]-dx[b[[j,a]],k])/2
         - Sum[gam[[o,j,a]]b[[o,k]],{o,idx}]),{k,idx}],
      {i,idx},{j,idx},{a,idx}];
    ric = Table[
      Sum[dx[dc[[i,j,a]],i]-dx[dc[[i,i,j]],a]+
        Sum[dc[[i,i,k]]gam[[k,j,a]]+gam[[i,i,k]]dc[[k,j,a]]
          -dc[[i,a,k]]gam[[k,i,j]]-gam[[i,a,k]]dc[[k,i,j]],{k,idx}],
       {i,idx}],{j,idx},{a,idx}];

    axD = Table[dx[ax[[j-1]],a]-Sum[gam[[o,j,a]]ax[[o-1]],{o,ab}],
      {j,ab},{a,ab}];
    hess = Table[dx[gradY[[j-1]],a]-Sum[gam[[o,j,a]]gradY[[o-1]],{o,ab}],
      {j,ab},{a,ab}];
    radial = (x h[x]/w-K'[x])gradY/2+(l-2)s[x]ax/2;
    angular = ((l-2)K[x]-w K''[x]-4x K'[x]+2h[x]+x h'[x])Y[y]q/2
        - h[x]hess/2+(2x s[x]+w s'[x])(axD+Transpose[axD])/2;
    rule = ((m^2/t-l)Y[y]+2y Y'[y])/t;
    cl[f_] := Factor[Together[f/.Y'''[y]->D[rule,y]/.Y''[y]->rule]];

    ode[j_,f_] := w D[f,{x,2}]+2(j+1)x D[f,x]+(j(j+1)-l)f;
    eqE = D[(x+1)^2 D[(x-1)e[x],x],x]/(x+1)-l e[x]-ode[1,e[x]];
    eqP = D[w D[w p[x],x],x]-l w p[x]-4p[x]-w ode[2,p[x]];
    eqC = D[(x+1)^3 (2c[x]+(x-1)c'[x]),x]/(x+1)^2-l c[x]-ode[2,c[x]];
    eqK = D[-4(4x p[x]+w p'[x])/(l-2),x]+4p[x]+4ode[2,p[x]]/(l-2);
    cl /@ Flatten[{ric[[1,ab]]-radial,ric[[ab,ab]]-angular,eqE,eqP,eqC,eqK}]
  ];

  (* Nonlinear test in a local coordinate patch. The shift is divergence free.
     Differentiate before evaluating the angular coordinates. The samples
     need not satisfy the equations to test the endpoint identities. *)
  endpoints = Module[
    {x,y,z,w,t,q,n,h,psi,s,p,em,chi,coords,idx,ab,patch,g,gi,dg,ddg,
     cl,at,low,ri,ra,tf,rr,gr,inv,du,df,tau,flux,ku,mue,rx,e0,a0,nn,
     pole,f0,ec,xi,frame,endpointScalar},
    w = x^2-1; q = DiagonalMatrix[{1/(1-y^2),1-y^2}];
    t = 2+y+x z/3+x^2/5;
    n = 1+w (x y+z+1)/20; h = Cancel[(n^2-1)/w];
    psi = (1+x)y z+y^2/3+x z^2/5;
    s = w {D[psi,z],-D[psi,y]};
    p = (x-y+z^2)/7;
    em = (x-1){x+y z,(x+z)y+1};
    chi = (x-1)^2(x y+z+y z);
    coords = {x,y,z}; idx = Range[3]; ab = {2,3};
    patch = {y->1/5,z->-1/3};
    cl[f_] := Cancel[Together[f]];
    at[f_] := cl[f/.patch];
    gr[f_] := Table[D[f,j],{j,coords}];
    pole[f_] := Table[cl[cl[f]/.x->j],{j,{-1,1}}];

    (* Direct lower-index Riemann tensor, independent of the slice formula. *)
    frame = Join[{s},IdentityMatrix[2]];
    g = DiagonalMatrix[{n^2,0,0}]+w t frame.q.Transpose[frame];
    gi = Map[cl,Inverse[g/.patch],{2}];
    dg = Table[D[g,coords[[i]]]/.patch,{i,idx}];
    ddg = Table[D[g,coords[[i]],coords[[j]]]/.patch,{i,idx},{j,idx}];
    low = Table[(dg[[i,j,l]]+dg[[j,i,l]]-dg[[l,i,j]])/2,
      {i,idx},{j,idx},{l,idx}];
    ri[i_,j_,k_,l_] := (ddg[[j,k,i,l]]+ddg[[i,l,j,k]]
        -ddg[[j,l,i,k]]-ddg[[i,k,j,l]])/2
        +low[[j,k]].gi.low[[i,l]]-low[[j,l]].gi.low[[i,k]];
    rr = Table[cl[Sum[gi[[i,k]]ri[i,j,k,l],{i,idx},{k,idx}]],{j,idx},{l,ab}];
    ra = rr[[ab,All]];
    tf = ra-(q/.patch) Tr[Inverse[q/.patch].ra]/2;
    nn = Join[{1},-s]/n;
    rx = (nn/.patch).rr;
    e0 = x h/2-D[t,x]/(2t);
    a0 = Map[at,gr[e0][[ab]]];

    (* Only endpoint values of the undifferentiated target factors occur.
       The regular multiplier exp(-2 w p) is one at either endpoint. *)
    f0 = (x-1)/(x+1);
    inv = Outer[Times,nn,nn]+DiagonalMatrix[{0,(1-y^2)/(w t),1/((1-y^2) w t)}];
    du = gr[w p]+{1/w,0,0}; df = gr /@ em;
    tau = gr[chi]+2(em[[1]]df[[2]]-em[[2]]df[[1]]);
    flux = n w t (inv.du);
    ku = Sum[D[flux[[i]],coords[[i]]],{i,idx}]/t
        + n w (tau.inv.tau/(2 f0^2)-Tr[df.inv.Transpose[df]]/f0);
    mue = -2(nn.du)du-((nn.tau)/(2 f0^2))tau+2(df.nn).df/f0;
    endpointScalar = e0-2p+(x+1)(em.em)/(x-1)^2;
    ec = at[ku+2endpointScalar];
    xi = rx+Map[at,mue[[ab]]]-Map[at,gr[endpointScalar][[ab]]];
    {Flatten[{Map[pole,tf,{2}],Map[pole,rx-a0],pole[ec],Map[pole,xi]}],
     FreeQ[Map[pole,ra,{2}],_DirectedInfinity|Indeterminate]}
  ];

  v1 = Length[linear]; v2 = Length[First[endpoints]];
  {v1,v2,v1===10 && v2===18 && Last[endpoints] &&
    And@@(#===0& /@ Join[linear,First[endpoints]])}
]
