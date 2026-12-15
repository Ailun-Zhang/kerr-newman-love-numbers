Module[{fromSTF,aa,bb,cc,dd,ff,gg,hh,ii,jj,kk,ee,de,unit,basis,cross,rot,bil,rot1,r3,rotA,f,ti,f1,f3,v,u,w,basis3,coef,red,xx,ch,qd,spinshift,check,pm,mp,dy,mat,n0,n2,n1,nm1,nm2,eps,k,ans},
fromSTF[{aa_,bb_,cc_,dd_,ff_}]:={{aa,cc,dd},{cc,bb,ff},{dd,ff,-aa-bb}};
ee=fromSTF[{aa,bb,cc,dd,ff}];de=fromSTF[{gg,hh,ii,jj,kk}];
unit={0,0,1};basis=IdentityMatrix[3];
cross[{xx_,yy_,zz_}]:={{0,-zz,yy},{zz,0,-xx},{-yy,xx,0}};
rot[u_,t_]:=cross[u].t-t.cross[u];
bil[p_,q_]:=Tr[p.q];
rot1[t_]:=rot[unit,t];r3[t_]:=Nest[rot1,t,3];
rotA[t_]:=rot1[t]+ch^2(-2 rot1[t]-5 r3[t]/4);
f[t_]:=Tr[t.t.t]-unit.t.unit Tr[t.t]/2;
ti[t_]:=bil[rotA[t],rot[t.unit,t]];
f1=bil[rot1[ee],rot[ee.unit,ee]];
f3=bil[r3[ee],rot[ee.unit,ee]];
v=Table[bil[rotA[ee],rot[basis[[k]],ee]],{k,3}];
u=unit.ee.unit; w=unit.ee.ee.unit;
basis3={Tr[ee.ee.ee],u Tr[ee.ee],u w,u^3};
coef=Array[xx,4]; red[expr_]:=coef/.First[Solve[Thread[CoefficientRules[Expand[expr-coef.basis3],{aa,bb,cc,dd,ff}][[All,2]]==0],coef]];
(* At fixed spin before imposing corotation, Q_D contraction times 1/2 is minus the anticommutator.
   At fixed total spin add the variation of -J E J/(2M). *)
qd=-bil[de,rotA[rot[ee.unit,ee]]+rot[ee.unit,rotA[ee]]];
spinshift=v.de.unit;
check=Expand[qd+spinshift-(D[ti[ee+eps de],eps]/.eps->0)];
pm={1,I,0};mp={1,-I,0};dy[t_,p_]:=Outer[Times,t,p];
mat=n0 (3 dy[unit,unit]-IdentityMatrix[3])+n2 dy[pm,pm]+nm2 dy[mp,mp]+n1(dy[unit,pm]+dy[pm,unit])+nm1(dy[unit,mp]+dy[mp,unit]);
ans={Expand[f1+2f[ee]],red[f3],red[ti[ee]],check,Collect[Expand[ti[mat]],ch],Expand[ti[mat]+2 f[mat]]}

]

