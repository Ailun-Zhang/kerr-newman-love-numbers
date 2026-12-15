(* Local tidal sensitivities on Newtonian conics.
   G=c=1, real data, radius>0, masses>0, fixed unit spin axis.
   lambda=(M+m)/m. At this order the spin and orbital plane are fixed.
   Verify the formulas in ORBITS.md directly from the six tensors.
   Load with Get["projectors.wl"]. No assignments escape the Module. *)
Module[
 {ee,rr,hh,uu,vv,aa,bb,cc,lam,delta,eta,sn,cs,
  id,nn,tt,kk,ss,crossOp,rot2,rot3,e2,e3,b2,b3,de2,db2,f3,g3,
  h0,hs,ha,hb,i,j,k,a2,bid,dt,ops,tests=0,verify,polyAvg,integral,
  orbit,iso,ell,rows,trace,orient,subset,thetaK,
  jweight,kweight,r0,rx,ry,cover,xAxis,yAxis},
 verify[statement_]:=If[TrueQ[statement],tests++,Print["Failed comparison ",tests+1];Abort[]];
 id=IdentityMatrix[3];{nn,tt,kk}=id;
 (* The triad follows the separation. Only contractions are evaluated here.
    rr is the separation, uu=(d rr/dt)/rr and hh=d phi/dt. *)
 ss={aa,bb,cc}; vv=rr(uu nn+hh tt);
 crossOp[v_]:=Transpose[Cross[v,#]&/@id];
 rot2[v_,a_]:=With[{q=crossOp[v]},q.a-a.q];
 rot3[v_,a_]:=Module[{q=crossOp[v]},
    Table[Sum[q[[i,k]]a[[k,j,ell]]+q[[j,k]]a[[i,k,ell]]+q[[ell,k]]a[[i,j,k]],
               {k,3}],{i,3},{j,3},{ell,3}]];
 e2=ee(3Outer[Times,nn,nn]-id);
 e3=(3ee/rr) Table[5nn[[i]]nn[[j]]nn[[k]]
    -nn[[i]]id[[j,k]]-nn[[j]]id[[i,k]]-nn[[k]]id[[i,j]],{i,3},{j,3},{k,3}];
 b2=rot2[vv,e2];
 b3=2rot3[vv,e3]/3;
 de2=-3uu e2+hh rot2[kk,e2];
 db2=-4uu b2+hh rot2[kk,b2];
 verify[AllTrue[Flatten[Expand[db2-rot2[vv,de2]]],#===0&]];
 verify[AllTrue[Flatten[Expand[Tr/@b3]],#===0&]];
 f3=Tr[e2.e2.e2]-ss.e2.ss Tr[e2.e2]/2;
 g3=Tr[e2.e2.e2]+3ss.e2.ss Tr[e2.e2]/2;
 h0=Tr[de2.de2];
 hs=ss.de2.de2.ss;
 ha=Tr[rot2[ss,de2].(ss.b3)];
 hb=Tr[rot2[ss,db2].(ss.e3)];
 a2[p_]:=Expand[Expand[p]/.cc^2->1-aa^2-bb^2];
 ops=a2/@{f3,g3,h0,hs,ha,hb};
 verify[ops===(Expand/@{9ee^3(1-aa^2),3ee^3(9aa^2-1),
      18ee^2(3uu^2+hh^2),
      9ee^2((1+3aa^2)uu^2-2aa bb uu hh+(aa^2+bb^2)hh^2),
      ee^2((60-108aa^2-72bb^2)hh^2-144aa bb uu hh),
      ee^2((-18+18aa^2+36bb^2)hh^2+288aa bb uu hh)})];
 dt[p_]:=Expand[-3uu ee D[p,ee]+(hh^2-uu^2-lam ee)D[p,uu]
       -2uu hh D[p,hh]+hh bb D[p,aa]-hh aa D[p,bb]];
 verify[(ops/.{aa->0,bb->0})[[1;;4]]===(Expand/@{9ee^3,-3ee^3,18ee^2(3uu^2+hh^2),9ee^2 uu^2})];
 verify[Expand[(h0-20a2[hs]/.{aa->0,bb->0})-18lam ee^3-18dt[ee^2 uu]]===0];
 bid={-3lam/2,3lam/2,-14/3,14,2,1};
 verify[Expand[bid.ops-18dt[ee^2(uu(1-3aa^2)+hh aa bb)]]===0];
 trace=(ops/.{aa->1,bb->0})+(ops/.{aa->0,bb->1})+(ops/.{aa->0,bb->0});
 verify[AllTrue[Expand[trace/3-{6ee^3,6ee^3,h0,h0/3,0,0}],#===0&]];

 (* A Kepler ellipse with semilatus rectum p and eccentricity eta.
    Divide the integral dt by 2 Pi m^3/(Sqrt[T] p^(15/2)).
    Term by term, ee->(1+eta cos phi)^3, hh->Sqrt[lam](1+eta cos phi)^2,
    uu->Sqrt[lam]eta sin phi (1+eta cos phi).
    Each integrand is polynomial after removing the time weight. *)
 polyAvg[p_]:=Module[{z=Expand[p],w},
   w=Expand[Sum[Coefficient[z,sn,2i](1-cs^2)^i,{i,0,Floor[Exponent[z,sn]/2]}]];
   If[w===0,0,Expand[Sum[Coefficient[w,cs,2i]Binomial[2i,i]/4^i,
                               {i,0,Floor[Exponent[w,cs]/2]}]]]];
 integral[p_]:=With[{ww=1+eta cs},
    polyAvg[Cancel[(p/.{ee->ww^3,hh->Sqrt[lam]ww^2,uu->Sqrt[lam]eta sn ww})/ww^2]]];
 orbit[xAxis_,yAxis_]:=integral/@(ops/.{aa->xAxis cs+yAxis sn,bb->-xAxis sn+yAxis cs});
 {r0,rx,ry}=orbit@@#&/@{{0,0},{1,0},{0,1}};
 rows={r0/.eta->0,rx/.eta->0,Coefficient[r0,eta,2],Coefficient[rx,eta,2],Coefficient[ry,eta,2]};
 verify[Expand[(rows.bid)]===ConstantArray[0,5]];
 verify[Factor[Det[rows[[All,1;;5]]]]===-137781000lam^3];
 cover=Append[rows,First[rows]/.lam->delta];
 verify[Expand[Det[cover]+2480058000lam^3(delta-lam)]===0];

 jweight=integral[ee^3];kweight=integral[ee^2 uu^2/lam];
 verify[Coefficient[jweight,eta,2]===21/2&&Coefficient[kweight,eta,2]===1/2];
 orient=Expand[(1-thetaK)r0+thetaK(rx+ry)/2];
 subset={{9,-3,18lam,0,60lam,-18lam},
         {-9/2,27/2,0,9lam,-90lam,27lam},
         {0,0,180lam,9lam,420lam,-126lam},
         {0,0,0,153lam/2,-630lam,189lam}};
 verify[Expand[orient-{jweight,thetaK jweight,kweight,thetaK kweight}.subset]===ConstantArray[0,6]];
 verify[Factor[Det[subset[[All,1;;4]]]]===1487160lam^2];
 iso=(r0+rx+ry)/3;
 verify[Expand[iso-jweight{6,6,0,0,0,0}-lam (jweight+10kweight){0,0,18,6,0,0}]
          ===ConstantArray[0,6]];
 verify[Expand[(iso/.eta->0)-(Coefficient[iso,eta,2]-21(iso/.eta->0)/2)/5]==={6,6,0,0,0,0}];
 {"PASS",tests}
]
