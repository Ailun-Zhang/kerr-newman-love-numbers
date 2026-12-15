(* Positive point sources for the real G22/G31 experiment.
   Distances in units D, masses in units m. Newtonian potential positive.
   Input triples are {mass, distance, unit direction}. Use D >> M, m/D << 1.
   The rotation parameter t=a/D for the gradient check satisfies |t|<1.
   The angular scan uses ca=cos(alpha), sa=sin(alpha), r0>0.
   Load with Get["sources.wl"]. *)
Module[
 {count=0,ok,flat,zero,id,ex,ey,ez,rvec,ux,uy,uz,free,
  anti,stf,mom,phi,base,star,pole,excess,eq2,oct,labels,ca,sa,
  aa,bb,rc,rs,scan,pj,r0,h0,
  vl,pr,amp,afactor,polynomial,t,spin2,ctr,l0,rawg,m3,start,sum3},
 ok[q_]:=If[TrueQ[q],count++,Print["Failure at comparison ",count+1];Abort[]];
 flat[v_]:=Flatten[{v}];
 zero[v_]:=ok[AllTrue[flat[v],Together[#]===0&]];
 id=IdentityMatrix[3];{ex,ey,ez}=id;rvec={ux,uy,uz};
 (* Spatial derivatives at zero of w/|d n-X| for a unit direction. *)
 stf[{mass_,rho_,vec_}]:={
    mass/rho,mass vec/rho^2,
    mass(3Outer[Times,vec,vec]-id)/rho^3,
    3mass Table[5vec[[i]]vec[[j]]vec[[k]]-vec[[i]]id[[j,k]]
      -vec[[j]]id[[i,k]]-vec[[k]]id[[i,j]],{i,3},{j,3},{k,3}]/rho^4};
 mom[list_]:=Total[stf/@list];
 phi[list_]:=Total[Function[row,row[[1]]/Sqrt[(row[[2]]row[[3]]-rvec).(row[[2]]row[[3]]-rvec)]]/@list];
 anti[weight_,radius_,axis_]:={{weight,radius,axis},{weight,radius,-axis}};
 start[c_,s_]:=With[{n=c ex+s ey,b=-s ex+c ey},
   {Sqrt[3]n/2+b/2,Sqrt[3]n/2-b/2}];
 free[c_,s_]:=With[{v=start[c,s]},Join[({1,1,#}&/@v),({4,2,-#}&/@v)]];
 base=free[1,0];
 star=Join[base,anti[3/2,1,ex]];
 pole=Join[base,anti[3/8,1,ez]];
 excess=Join[base,anti[3/4,1,ez]];
 amp=-45Sqrt[3]/64;
 oct[mat_]:=Expand[Sum[mat[[i,j,k]]rvec[[i]]rvec[[j]]rvec[[k]],{i,3},{j,3},{k,3}]/6];
 labels[mat_]:={3mat[[3,3]]/4,(mat[[1,1]]-mat[[2,2]]-2I mat[[1,2]])/8};
 Do[
    {l0,ctr,eq2,sum3}=mom[test];
    zero[ctr];zero[Tr[eq2]];zero[Tr/@sum3];
    zero[oct[sum3]-2amp ux(uz^2-rvec.rvec/5)];
    (* Independent direct differentiation of the full six-source potential. *)
    vl=phi[test];
    zero[(Table[D[vl,rvec[[i]],rvec[[j]]],{i,3},{j,3}]/.Thread[rvec->0]) -eq2];
    zero[(Table[D[vl,rvec[[i]],rvec[[j]],rvec[[k]]],{i,3},{j,3},{k,3}]/.Thread[rvec->0]) -sum3],
    {test,{star,pole,excess}}];
 zero[labels[mom[star][[3]]]-{-9/2,27/16}];
 zero[labels[mom[pole][[3]]]-{-9/8,9/16}];
 zero[labels[mom[excess][[3]]]-{0,9/16}];
 zero[mom[pole][[3]]-3(3Outer[Times,ex,ex]-id)/2];
 afactor[kRatio_,ySpin_]:=14-443ySpin-3kRatio(7+44ySpin);
 zero[afactor[-8/3,spin2]-(70-91spin2)];
 zero[afactor[-2,spin2]-(56-179spin2)];
 zero[afactor[0,spin2]-(14-443spin2)];
 zero[{afactor[-8/3,10/13],afactor[-2,56/179],afactor[0,14/443]}];
 (* r0=|2-exp(-2i alpha)| and h0=Sqrt[r0].
    pj is the rank-one projector onto the extra equatorial axis.
    Its xx component is positive throughout the scan. *)
 rc=2-ca^2+sa^2;rs=2ca sa;
 pj={{r0+rc,-rs,0},{-rs,r0-rc,0},{0,0,0}}/(2r0);
 polynomial[t0_]:=Last[PolynomialReduce[Expand[Numerator[Together[t0]]],
                            {ca^2+sa^2-1,r0^2-1-8sa^2},{ca,r0,sa}]];
 pr[expr_]:=ok[AllTrue[flat[expr],polynomial[#]===0&]];
 pr[{Tr[pj]-1,pj.pj-pj,rc^2+rs^2-r0^2}];
 scan=Join[free[ca,sa],anti[3/(4h0),1/h0,{aa,bb,0}],anti[3/(8h0),1/h0,ez]];
 {l0,ctr,eq2,sum3}=mom[scan];
 pr[l0-33/4];pr[ctr];
 eq2=Expand[eq2]/.{aa^2->pj[[1,1]],bb^2->pj[[2,2]],aa bb->pj[[1,2]]}/.h0^2->r0;
 pr[eq2-3(3Outer[Times,ex,ex]-id)];
 pr[labels[eq2]-{-9/4,9/8}];
 pr[oct[sum3]-2amp(ca ux+sa uy)(uz^2-rvec.rvec/5)];
 pr[Tr/@sum3];
 (* Every group has zero m=3 weight separately. The equatorial pairs
    have separation pi/3 or pi, and the poles give zero. *)
 m3[v_]:=(v[[1]]-I v[[2]])^3;
 pr[Total[m3/@start[ca,sa]]];
 zero[m3[{aa,bb,0}]+m3[{-aa,-bb,0}]];
 zero[m3[ez]];
 (* Differentiate the complex-displaced potential before projecting.
    The real gradient is the support acceleration; the inertial term
    in the carried axes has its opposite sign. *)
 rawg=Table[D[phi[base],rvec[[j]]],{j,3}]/.Thread[rvec->{0,0,I t}];
 zero[Table[SeriesCoefficient[rawg[[j]],{t,0,2}],{j,3}]-9Sqrt[3]ex/8];
 zero[-8amp/5-9Sqrt[3]/8];
 zero[Table[(D[2amp ux(uz^2-rvec.rvec/5),rvec[[j]]]/.Thread[rvec->{0,0,I t}]),{j,3}]
       -9Sqrt[3]t^2 ex/8];
 zero[mom[pole][[3]].ez+3ez/2];
 pr[eq2.ez+3ez];
 {"PASS",count}
]
