(* Transverse dipoles. Coordinates x,y,w with w=i phi. The common exp(m w)
   is suppressed. k is the indicial variable. The equations are identities
   in k and therefore also apply to k + d/d(log x). *)
Module[{x,y,w,k,b,u,a,h,s,xx,idx,ab,g,gi,conn,cl,mode,rows,td,
    curlSamples,angular,tilt,regular},
  s = 1-y^2; h = Sqrt[s]; xx = {x,y,w}; idx = Range[3]; ab = {2,3};
  g = DiagonalMatrix[{1,x^2/s,-x^2 s}]; gi = Inverse[g];
  conn = Table[
    Sum[gi[[i,o]] (D[g[[o,j]],xx[[z]]] + D[g[[o,z]],xx[[j]]]
       - D[g[[j,z]],xx[[o]]])/2,{o,idx}],{i,idx},{j,idx},{z,idx}];
  cl[f_] := Factor[Together[f]];
  mode[m_] := Module[
    {dx,dy,ax,shape,hg,pe,pa,kk,metric,dc,ric,ii,target,aa,bb,cc,dd,source,
     tr,div,expected,cp,cm,v1,v2,ry,rw,force,curl,det,lt,lr,vec,low,
     shear,lin,spin,flat,test},
    dx[f_,i_] := If[i==3,m f,D[f,xx[[i]]]];
    dy = {D[h,y],m h}; ax = {m h/s,s D[h,y]};
    shape[r_,v_,t_] := {{r h,x v[[1]],x v[[2]]},
      {x v[[1]],x^2 t h/s,0},{x v[[2]],0,-x^2 t h s}};
    metric = x^k shape[hg,pe dy+pa ax,kk];
    dc = Table[
      Sum[gi[[i,o]] ((dx[metric[[o,j]],z]+dx[metric[[o,z]],j]
        -dx[metric[[j,z]],o])/2-Sum[metric[[o,l]]conn[[l,j,z]],{l,idx}]),
        {o,idx}],{i,idx},{j,idx},{z,idx}];
    ric = Table[
      Sum[dx[dc[[i,j,z]],i]-dx[dc[[i,i,j]],z]+
       Sum[dc[[i,i,l]]conn[[l,j,z]]+conn[[i,i,l]]dc[[l,j,z]]
         -dc[[i,z,l]]conn[[l,i,j]]-conn[[i,z,l]]dc[[l,i,j]],{l,idx}],
        {i,idx}],{j,idx},{z,idx}];
    ii = hg-2pe-k kk;
    target = shape[(k+1)ii,ii dy/2,(k+3)ii/2];

    (* Contracted Bianchi equations for an arbitrary Ricci right side. *)
    source = x^(k-2)shape[aa,bb dy+cc ax,dd];
    tr = gi.source-IdentityMatrix[3]Tr[gi.source]/2;
    div = Table[Sum[dx[tr[[i,j]],i]+
      Sum[conn[[i,i,l]]tr[[l,j]]-conn[[l,i,j]]tr[[i,l]],{l,idx}],
      {i,idx}],{j,idx}];
    expected = Join[{((1+k/2)aa-2bb-k dd)h},((k+1)bb-aa/2)dy+(k+1)cc ax];

    (* Changes of the force and curl from the growing dipole. *)
    v1 = b/x-b u y/x^2; v2 = b/x+b u y/x^2;
    ry = D[v1,x]D[cm x h,y]+D[v1,y]D[cm x h,x]
        +D[v2,x]D[cp x h,y]+D[v2,y]D[cp x h,x];
    rw = m x h (cm D[v1,x]+cp D[v2,x]);
    force = cl[-3 Coefficient[Expand[rw],x,-1]/(m h)];
    curl = cl[x^2(D[rw,y]-m ry)/h];
    det = Det[{{D[force,cp],D[force,cm]},{D[curl,cp],D[curl,cm]}}];

    (* For Y log x use the regular extra metric 2 d(log x) Y_flat.
       The first relevant scalar residual is at x^-4 before rescaling. *)
    vec = {lt h,lt s D[h,y]/x+lr m h,-lt m h/(x s)-lr D[h,y]};
    low = g.vec;
    flat = Table[dx[low[[j]],i]+dx[low[[i]],j]
       -2Sum[conn[[l,i,j]]low[[l]],{l,idx}],{i,idx},{j,idx}];
    shear = Table[(KroneckerDelta[i,1]low[[j]]+KroneckerDelta[j,1]low[[i]])/x,
      {i,idx},{j,idx}];
    lin = Tr[gi.shear]gi/2-gi.shear.gi;
    spin[v_] := cl[Sum[dx[x^2 lin[[i,j]]D[v,xx[[j]]],i],{i,idx},{j,idx}]/(x^2 h)];
    test = Table[With[{z0=Expand[spin[b/x-sg b u y/x^2]]},
      {Coefficient[z0,x,-3],Coefficient[z0,x,-4]+3b(lt+sg m u lr)}],
      {sg,{-1,1}}];
    cl /@ Flatten[{
      (ric-target)/.x->1,(div-expected)/.x->1,
      force-3b(cp+cm),curl+3b u m(cp-cm),det-18b^2 u m,flat,test}]
  ];

  (* Leading torque of a Maxwell growth and an independent decay. *)
  td[l_] := Module[{tf=s^(l/2),dg=y s^((l-1)/2),t1,t2},
    t1=-2(l tf D[dg,y]-(l+1)dg D[tf,y]);
    t2=-2(l(1-l)tf dg-(l+1)l dg tf);
    Integrate[Expand[cl[h(D[t2,y]-t1)]],{y,-1,1}]/Integrate[s,{y,-1,1}]
  ];
  rows = Join[mode[-1],mode[1]];
  curlSamples = Table[td[l],{l,2,6}];
  angular = Table[cl[h D[y s^((l-1)/2),y]+(l-1)y/h (y s^((l-1)/2))-s^(l/2)],
     {l,2,6}];
  tilt = -256/525-1696a^2/525-16948a^4/5775-1864a^6/405405;
  regular = Reduce[tilt>=0,a,Reals]===False;
  {Length[rows],Length[angular],curlSamples,
    regular && curlSamples==={8,48/5,384/35,256/21,1024/77} &&
    And@@(#===0& /@ Join[rows,angular])}
]
