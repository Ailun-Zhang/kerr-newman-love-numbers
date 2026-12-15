Module[{r,s,tau,delta,lambda,eps,nu,dq,gr0,source,g,aa,bb,cc,E1,E2,E3,spin,op,target,mass,ct,ct0,ct1,bt,p0,ps,hs,fields,stage,integration,
 fp,f,lambda0,potential,slope,asym,raw,deriv,weight,limit1,limit2},
(* Riemann electric tensor is STF projected. Static lapse variation yields two spatial derivatives. *)
tau=s^4/(1+s^4);
delta=lambda tau(1-tau)(2tau-1)^2;
limit1=Integrate[Together[delta/lambda]/s,{s,0,Infinity}];
limit2=Integrate[s Together[delta/lambda],{s,0,Infinity}];
potential=(Log[r/eps]+1+lambda/12)/r;
gr0=Together[(D[potential,{r,2}]-D[potential,r]/r)/2];
slope=Together[r^3(2/3)gr0-Log[r/eps]];
weight=Together[D[r^-3,{r,2}]-D[r^-3,r]/r];
(* Static Green constant -> contact in the measured 02 projection. *)
bt=-16/45;raw=-1414451/2083725;
ct0=Expand[raw-bt (1/5+lambda/12)];
ct1=Expand[raw-bt slope];
(* TT plane waves. h1,2 travel on z, h3 on x. Frequencies w,w,-2w. *)
spin={0,0,1};
E1=DiagonalMatrix[{1,-1,0}];E2=E1;E3=DiagonalMatrix[{0,1,-1}];
op[g_]:=Tr[g.g.g]-spin.g.spin Tr[g.g]/2;
target=Expand[op[nu^2(aa E1+bb E2+4cc E3)/2]];
deriv=D[target,aa,bb,cc]//Expand;
{limit1,limit2,weight,slope,ct0,ct1,Expand[ct1-ct0],deriv,
Expand[(ct1-(ct1/.lambda->0)+bt lambda limit1)deriv],Expand[ct1+bt slope-raw]}
]
