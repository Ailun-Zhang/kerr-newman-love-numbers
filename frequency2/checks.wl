(* Independent algebraic checks of the curvature ring and mixing.
   G=c=M=1. Real spin chi with |chi|<1, real frequency and c.
   Here sRad=+2 or -2, m=0,...,+/-2, u=i chi, p=i m chi.
   Timing and companion spin corrections are outside these checks.
   Load using Get["checks.wl"]. *)
Module[
 {count=0,check,zero,ep,bb,et,eb,ea,ec,ba,bc,cross,wedge,mat,
  psi,tt,rad,th,az,lvec,nvec,mvec,mbvec,dx,dl,lam,m,chi,p,a2,ss,kk,zz,
  b1,b2,matched,szi,g4,gi,xi,z,fi,uu,xb,base,sky,err,h,singe,sg,mp,
  e2,e3,b3,t,tri,cr,mag,bhat,proj,ctl,w,eps,c,lin,quad,ring,y,origin,dd,
  slow,clock,rate,angular,axes,cm,t0,hc,ax,ang,magconst,magmix},
 check[statement_]:=If[TrueQ[statement],count++,Print["Failed comparison ",count+1];Abort[]];
 zero[q_]:=check[Together[q]===0];
 (* Vacuum Weyl curvature in the equatorial Carter tetrad. For the
    ordered bivectors (01,02,03,23,31,12) and the sign of E in ORBITS.md
    the electric blocks are -E and E. Equatorial reflection sets the
    theta off-diagonal E components and diagonal B components to zero. *)
 et=DiagonalMatrix[{2ep,-ep,-ep}]+zz{{ea,0,ec},{0,eb,0},{ec,0,-ea-eb}};
 bb=zz{{0,ba,0},{ba,0,bc},{0,bc,0}};
 mat=ArrayFlatten[{{-et,bb},{bb,et}}];
 wedge[v_,u_]:=Join[First[v]Rest[u]-First[u]Rest[v],Cross[Rest[v],Rest[u]]];
 psi[v_,u_]:=wedge[v,u].mat.wedge[v,u];
 {tt,rad,th,az}=IdentityMatrix[4];
 lvec=(tt+rad)/Sqrt[2];nvec=(tt-rad)/Sqrt[2];
 mvec=(th+I az)/Sqrt[2];mbvec=(th-I az)/Sqrt[2];
 dl=Coefficient[Expand[Tr[et.et-bb.bb]/6],zz]/(2ep);
 dx=Coefficient[Expand[-2psi[rad,th]],zz]-2dl;
 zero[dx-(ea+2eb)];
 zero[dx+Coefficient[Expand[psi[lvec,mvec]+psi[nvec,mbvec]],zz]];
 (* Pure separated quadrupole. Static seed and dynamic log coefficients. *)
 p=I m chi;a2=chi^2;
 lam=1-m^2/9-(1+16/6)(9-m^2)/63;
 zero[lam-10(9-m^2)/189];
 b1=8p(p^2+a2-1)(p^2+4a2-4)/15;
 b2=-8(5p^6+25p^4 a2+65p^4+20p^2 a2^2+230p^2 a2-250p^2+72a2^2-144a2+72)/135;
 zero[((I b1/.m->2)/.chi->0)];
 zero[(I b1/.m->2)+64chi(1+3chi^2)/15];
 zero[(-b2/.m->2)-64(9+107chi^2+24chi^4)/135];
 (* Angular normalization from the independent Cartesian calculation. *)
 zero[(1/9-2/3)+5/9];
 zero[(7/9-4/3)+5/9];
 matched=-(b2-5p b1/9)/3;
 szi=2(32(9+97chi^2-6chi^4)/405-(4-m^2)16(chi^2+23)chi^2/(6*27)
       +(m^2-4)(m^2-1)64chi^4/(6*27));
 check[AllTrue[Table[Expand[matched-szi]/.m->kk,{kk,-2,2}],Together[#]===0&]];
 zero[Coefficient[Expand[matched],chi,2]-(-1152+1840m^2)/405];
 zero[Coefficient[Expand[matched],chi,2]-4(1552/405-184(4-m^2)/(27*6))];
 (* Static modulus over the equatorial ring, no angular normalization fit. *)
 p=2uu;a2=-uu^2;fi=1-2z+a2 z^2;
 g4=1+z(2p-4)+z^2(2p^2-6p+2a2+4)+z^3(4p^3/3-4p^2+10p a2/3+8p/3-4a2)
       +z^4(2p^4/3-4p^3/3+8p^2 a2/3-2p^2/3-10p a2/3+4p/3+a2^2);
 xi=-z-z^2-(4-a2)z^3/3-(8-4a2)z^4/4-(16-12a2+a2^2)z^5/5;
 xb=(fi+g4/fi)/2;
 base=xb (xb/.uu->-uu);
 zero[SeriesCoefficient[Exp[p xi]xb,{z,0,5}]-4uu(-4-5uu+12uu^2)/15];
 zero[SeriesCoefficient[base,{uu,0,0}]-(1-2z)^2];
 zero[SeriesCoefficient[base,{uu,0,2}]
     -2z^2(9-54z+102z^2-48z^3-8z^4-32z^5-8z^6)/(9(1-2z)^2)];
 (* First-frequency gravitational moment shift from the static magnetic
    octupole. Orbital axes n=x, tangent=y and normal z, so v/r=Omega. *)
 tri=IdentityMatrix[3];{rad,t,az}=tri;
 cr=Transpose[Cross[t,#]&/@tri];
 e2=3Outer[Times,rad,rad]-tri;
 e3=3Table[5rad[[i]]rad[[j]]rad[[k]]-rad[[i]]tri[[j,k]]
             -rad[[j]]tri[[i,k]]-rad[[k]]tri[[i,j]],{i,3},{j,3},{k,3}];
 b3=(2/3)Table[Sum[cr[[i,h]]e3[[h,j,k]]+cr[[j,h]]e3[[i,h,k]]
               +cr[[k,h]]e3[[i,j,h]],{h,3}],{i,3},{j,3},{k,3}];
 proj[q_]:=(rad-I t).q.(rad-I t)/4;
 zero[proj[e2]-3/4];
 zero[proj[az.b3]+5/2];
 ctl=proj[az.b3]/(2proj[e2]);
 zero[ctl+5/3];
 (* Boosted observer effect E -> E + R_v B at first order. *)
 mag=Outer[Times,rad+I t,az]+Outer[Times,az,rad+I t];
 magmix=cr.mag-mag.cr;
 magconst=az.magmix.az-t.magmix.t;
 zero[magconst+2];
 lin=-64chi(1+3chi^2)/15;quad=64(9+107chi^2+24chi^4)/135;
 ring=Expand[lin(w-4chi eps)+(quad+lin(2/3-magconst)chi c)w^2];
 zero[Coefficient[ring,w,2]-64(9+(107-24c)chi^2+(24-72c)chi^4)/135];
 origin=Expand[ring/.{c->ctl,w->2w,eps->-y w^2/2}];
 zero[Coefficient[Coefficient[origin,w,2],chi,2]-12544/45+128y/15];
 zero[Coefficient[Coefficient[origin,w,2],chi,4]-4096/15+128y/5];
 zero[Coefficient[Expand[ring/.{chi->zz chi,w->zz w,eps->zz^2 eps}],zz,2]
      -64w(w-chi)/15];
 zero[428/105 (1/7)+6848/135-339404/6615];
 {"PASS",count}
]
