(* Circular matching identities. All parameters are real.
   X=M/(M+m), 0<X<1, Y=1-X, lambda=1/Y and x=[(M+m) Omega]^(1/3).
   The PN formulas are formal expansions at x=0 with finite spin.
   The spinning test body branch assumes 0<y=(m Omega)^(2/3)<1/3.
   Load with Get["clock.wl"]. *)
Module[
 {xx,yy,vv,gg,chi,rr,kk,tt,cf,cg,dd,yvar,w2,ep,lambda,orbit3,frame3,
  omega3,dyn,cc,base,prj,f,u,z2,gg2,r2,ed,gg1,ky,kap,coeff,
  tests=0,check,bracket,extra,comoving,ax,az,mix,drv,vel,dtAmp,dtAx,
  drift,cal,Z0,f1,f2,y1,y2,wrate,obs,raw,oy},
 check[statement_]:=If[TrueQ[statement],tests++,Print["Failed comparison ",tests+1];Abort[]];
 yy=1-xx; lambda=1/yy;
 (* Terms involving two powers beyond the spin order of interest are dropped.
    orbit3 and frame3 follow Poisson, Eqs. (11), (116), companion spin zero. *)
 orbit3=xx(2xx+3yy)chi;
 frame3=xx(2xx+(3+2gg)yy)chi;
 omega3=Expand[(orbit3-frame3)/2];
 check[Expand[omega3+gg xx yy chi]===0];
 (* w=M Omega=xx vv^3, eps=M^2 g0= -yy w^2/2,
    w2=M times the local m=2 frequency in gamma=gg axes.
    Only the spin term of relative order vv^3 is needed below. *)
 ep=-yy (xx vv^3)^2/2;
 w2=2xx vv^3 (1+omega3 vv^3);
 comoving=Expand[w2-4(1+gg)chi ep];
 check[Expand[comoving-2xx vv^3-2chi yy (xx vv^3)^2]===0];
 check[FullSimplify[xx yy<=1/4,Assumptions->0<xx<1]];
 check[Together[Coefficient[-64chi comoving/15,chi,2]/(yy (xx vv^3)^2)]===-128/15];
 check[Together[Coefficient[-64chi comoving/45,chi,2]/(yy (xx vv^3)^2)]===-128/45];
 (* Pattern calibration from the external electric tide.
    Real co-rotating quadrupole amplitudes in a basis aligned at one instant. *)
 ax=DiagonalMatrix[{-az+mix,-az-mix,2az}];
 Z0={{0,-1,0},{1,0,0},{0,0,0}};
 drv=Z0.ax-ax.Z0;
 cal=vel drv+DiagonalMatrix[{-dtAx+dtAmp,-dtAx-dtAmp,2dtAx}];
 check[Expand[Tr[drv.drv]-8mix^2]===0];
 check[Together[Tr[drv.cal]/Tr[drv.drv]-vel]===0];
 (* Calibration error in pattern rate w, measured independently.
    The quantities below compare Y1 != Y2 at a common nonzero label tt. *)
 wrate[oy_,drift_]:=tt+chi tt^2 drift;
 obs[oy_,drift_]:=Coefficient[Expand[-128chi wrate[oy,drift]/15-128chi^2 tt^2 oy/15],chi,2];
 raw=Together[(obs[y1,f1]-obs[y2,f2])/(tt^2(y1-y2))];
 check[Together[raw+128(1+(f1-f2)/(y1-y2))/15]===0];
 check[Together[(raw/.{f1->2(1-y1),f2->2(1-y2)})-128/15]===0];
 check[Together[raw+128Coefficient[Expand[wrate[y1,f1]-wrate[y2,f2]],chi]/(15tt^2(y1-y2))+128/15]===0];
 (* A radius-independent multiplicative change of ring amplitude shifts
    the weighted log W by a polynomial of degree two in rho. *)
 check[Coefficient[Expand[(1-2rr)^2 extra],rr,5]===0];
 (* In the reduced action use C_gamma=C+2 gamma D. Angular velocity
    of the carried axes relative to gamma=0 is gamma a m/r^3. *)
 dyn=Together[18(2orbit3+omega3)/(xx yy chi)];
 check[Together[dyn-18(6+4xx/yy-gg)]===0];
 cc=9(cf+2gg dd)-3cg;
 base=Together[cc+dyn dd];
 check[Together[base-9cf+3cg-18(6+4xx/yy)dd]===0];
 prj=base/.{cf->-16/45,cg->0,dd->-8/45};
 check[Together[prj+16(7+4xx/yy)/5]===0];
 bracket=(base+lambda extra)/.xx->1-1/kk;
 check[Together[bracket-9cf+3cg-36dd-kk(72dd+extra)]===0];
 check[Expand[tt D[tt^6 base,tt]-tt^6 base-5tt^6 base]===0];

 (* Independent MPD check in the small-body limit. yvar=(m Omega)^(2/3),
    kappa=a Omega. Bini et al. (14) implies u=m/r=yvar(1+kappa) at linear spin. *)
 u=yvar(1+kap); f=1-2u; r2=yvar^3/u^2; z2=f-r2;
 check[Together[SeriesCoefficient[z2,{kap,0,1}]]===0];
 gg2=f/z2; (* gamma^2 of the circular boost *)
 ed=DiagonalMatrix[{3gg2-1,-1,2-3gg2}];
 gg1={{0,-1,0},{1,0,0},{0,0,0}};
 check[Together[Tr[MatrixPower[gg1.ed-ed.gg1,2]]-18gg2^2]===0];
 check[Together[Tr[ed.ed.ed]-ed[[3,3]] Tr[ed.ed]/2-9gg2^2(3gg2-2)]===0];
 check[Together[Tr[ed.ed.ed]+3ed[[3,3]] Tr[ed.ed]/2-3(2-3gg2)^3]===0];
 (* Proper FW angular rate divided by Omega is (1-3u)/z^2. *)
 ky=gg2^2(1-3u)/z2 (1+kap)^6;
 coeff=Together[(D[ky,kap]/ky/.kap->0)];
 check[Together[coeff-(6-4yvar/(1-2yvar)-3yvar/(1-3yvar))]===0];
 check[(coeff/.yvar->0)===6];
 check[Together[(dyn/.{gg->0,xx->0})-18(coeff/.yvar->0)]===0];
 {"PASS",tests}
]
