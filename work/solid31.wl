(* Neutral physical Maxwell 31 incident and reciprocal decay checks.
   Flat, oblate ingoing chart, u=i a. Strip sqrt(1-y^2) exp(i m phitilde).
   The physical magnetic potential is Im zeta. Use m = +/-1 independently. *)
Module[{u,spin,rr,yy,s,hh,leg,pot,cart,past,check,weights,mu,sol,all,
        eq,dual},
  u=I spin; s=1-yy^2;
  hh[1]=1; hh[2]=yy; hh[3]=yy^2-1/5;
  leg[l_,m_,p_,n_] := Module[{co,rad,k},
    co[-1]=0; co[0]=1;
    Do[k=p-h;
       co[h]=Factor[(u^2 (k+2)(k+1) co[h-2]-2 u m(k+1) co[h-1])/
         (k(k-1)-l(l+1))], {h,1,n}];
    rad=Sum[co[h] rr^(p-h),{h,0,n}];
    If[p>0 && !TrueQ[Expand[(rr^2-u^2)D[rad,{rr,2}]+
           2 u m D[rad,rr]-l(l+1)rad]===0],Abort[]];
    rad];
  pot[l_,m_,b_,growing_] := Module[{rad,chir,p},
    rad=If[growing,leg[l,m,l+1,l+1],leg[l,m,-l,3-l]];
    chir[e_] := Factor[(If[b==1,1,I e]) (hh[l]rad-
        e u((1-yy^2)D[hh[l],yy]-yy hh[l]+e m hh[l])
        D[rad,rr]/(l(l+1)))/(rr+e u yy)];
    p={chir[1],chir[-1]}; Factor /@ {(p[[1]]+p[[2]])/2,(p[[1]]-p[[2]])/(2 I)}];
  cart[l_,m_] := (rr+m u) Switch[l,1,1,2,rr yy,3,(rr yy)^2-(rr^2-u^2 s)/5];
  past[l_,m_] := cart[l,m]/(rr^2-u^2 s)^(l+1/2);
  mu[l_] := (2l+1)Integrate[s hh[l]^2,{yy,-1,1}]/2;
  weights=Table[mu[l],{l,1,3}];
  sol={1,8 spin/15,-8 spin^2/25};
  dual=Map[Factor,sol Reverse[weights]/mu[3]];
  check[m_] := Module[{gr,dec,expected,tail},
    gr={pot[3,m,1,True],pot[2,m,2,True],pot[1,m,1,True]};
    eq=Factor /@ (sol.gr-{cart[3,m],0});
    dec={pot[3,m,1,False],pot[2,m,2,False],pot[1,m,1,False]};
    (* Read the electric solid octupole after subtracting its entire
       lower *electric* multipole. The magnetic quadrupole has no
       electric component of its own at order r^-3. *)
    expected=dual past[3,m]+{0,0,past[1,m]};
    tail=Map[Normal[Series[#,{rr,Infinity,4}]]&,dec[[All,1]]-expected];
    {eq,Factor /@ tail}];
  all=Table[check[m],{m,{-1,1}}];
  <|"mu 11,21,31"->weights,"incident 31V,21W,11V"->sol,
    "dual decay"->dual,"residuals"->all,"Passed"->TrueQ[AllTrue[Flatten[all],#===0&] && weights=={2,2/3,16/75} && dual=={1,5 spin/3,-3 spin^2}]|>
]
