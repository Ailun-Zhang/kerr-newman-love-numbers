(* Normalization of the mixed derivative, angular rotation and loop work. *)
Module[{z,ee,vv,ww,t0,xx,kk1,kk2,kk3,kk4,scales,radial,loop,
  partial,tt,common,mu66,h66,cross,single,R1,R2,boost,metric,cc,ss,
  residues,charge,harm,lambda,rat,inv,ef,passed,deriv},
 (* Four labeled inputs, the monomial has no repeated amplitudes. *)
 radial=Integrate[(kk1+kk2+kk3+kk4)lambda^3,{lambda,0,1}];
 scales=(radial /. {kk1->kk1+R1,kk2->kk2+R2,kk3->kk3+tt,kk4->kk4-R1-R2-tt})-radial;
 loop=Integrate[kk4 xx^3/6,{ww,0,vv}]-Integrate[kk1 vv ee^2/2,{ee,0,xx}];
 partial=Factor[loop-(kk4-kk1)xx^3 vv/6];
 (* t0=tanh x. kki use the flux-normalized pair, i=1..3 or 4. *)
 common=(1+3t0^2)/(3t0+t0^3);
 rat=Together[(1+1/t0/common)/4-(1+t0^2)/(1+3t0^2)];
 inv=Together[1-1/(3t0 common)-8t0^2/(3(1+3t0^2))];
 ef=Together[3common(1-1/(3t0 common))-8t0/(3+t0^2)];
 (* Explicit contact terms. The 2246 and 2266 tests use monic harmonics. *)
 residues=Table[Integrate[harm,{z,-1,1}]/2,{harm,{
     (1-z^2)^3(z^2-1/5)^3,(1-z^2)^6(z^2-1/7),
     (1-z^2)^6(z^4-6 z^2/11+1/33)}}];
 mu66=13 Integrate[(1-z^2)^6,{z,-1,1}]/2;
 h66=4^6 8! 4! (6!)^2/(13!12!);
 boost={{cc,ss},{ss,cc}}; metric=DiagonalMatrix[{1,-1}];
 charge=Expand[Transpose[boost].metric.boost-(cc^2-ss^2)metric];
 single=Together[2mu66 h66(-84)(8/1365)];
 (* Maxwell 31 in the neutral solid convention. *)
 cross=Factor[6(16/5)(16/525)(1024/375375)];
 deriv=Expand[radial-(kk1+kk2+kk3+kk4)/4];
 passed=TrueQ[{deriv,Expand[scales],partial,rat,inv,ef}===ConstantArray[0,6] &&
   charge===ConstantArray[0,{2,2}] && single==-67108864/22319572275 &&
   cross==524288/328453125 && residues=={-1024/1876875,-8192/315315,16384/8423415}];
 <|"Passed"->passed,"ray"->radial,"scale,loop,ray ratio,loop ratio and hyperbolic residuals"->
  {Expand[scales],partial,rat,inv,ef},"boost residuals"->charge,
   "contact spherical averages"->residues, "mu66,h62,neutral 2246 C0"->{mu66,h66,single},
   "neutral 3133 C0"->cross|>
]
