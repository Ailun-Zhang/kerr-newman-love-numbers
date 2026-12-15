Module[{x,y,w,m,L,hh,kk,pp,k,Y0,H0,H1,s,g,gi,h,trace,xx,ab,t,i,j,a,b,u,
dg,wh,c0,cv,rr,idx,xf,xa,sa,d,rxy,rab,rrr,e,tx,tt,Dh,nh,nw,wv,dim,z,der0,ind,rleft,left},
(* x radial, y=cos(theta), w=i phi. Test the full stationary 3-metric Ricci indicial map. *)
s=1-y^2; xx={x,y,w};wv={0,1,1};idx=Range[3];ab={2,3};
g=DiagonalMatrix[{1,x^2/s,-x^2 s}]; gi=Inverse[g];sa=DiagonalMatrix[{1/s,-s}];
c0=Table[Sum[gi[[t,a]](D[g[[a,i]],xx[[j]]]+D[g[[a,j]],xx[[i]]]-D[g[[i,j]],xx[[a]]])/2,{a,idx}],{t,idx},{i,idx},{j,idx}];
xa={m Y0[y]/s,s Y0'[y]};
h=x^k Exp[m w] {{hh Y0[y],x pp xa[[1]],x pp xa[[2]]},{x pp xa[[1]],x^2 kk Y0[y]/s,0},{x pp xa[[2]],0,-x^2 kk s Y0[y]}};
cv=Table[Sum[gi[[t,a]]((D[h[[a,i]],xx[[j]]]+D[h[[a,j]],xx[[i]]]-D[h[[i,j]],xx[[a]]])/2-Sum[h[[a,b]]c0[[b,i,j]],{b,idx}]),{a,idx}],{t,idx},{i,idx},{j,idx}];
rr=Table[Sum[D[cv[[a,i,j]],xx[[a]]]-D[cv[[a,i,a]],xx[[j]]]+
Sum[cv[[a,a,b]]c0[[b,i,j]]+c0[[a,a,b]]cv[[b,i,j]]-cv[[a,j,b]]c0[[b,i,a]]-c0[[a,j,b]]cv[[b,i,a]],{b,idx}],{a,idx}],{i,idx},{j,idx}];
e=Y0''[y]->((m^2/s-L)Y0[y]+2y Y0'[y])/s;
der0[t_,j_]:=If[j==2,D[t,y],m t];
nh={Y0'[y],m Y0[y]};
nw=Table[der0[xa[[i-1]],j]-Sum[c0[[a,i,j]]xa[[a-1]],{a,ab}],{i,ab},{j,ab}];
Dh=Table[der0[nh[[i-1]],j]-Sum[c0[[a,i,j]]nh[[a-1]],{a,ab}],{i,ab},{j,ab}];
rrr=((k+L/2)hh-k(k+1)kk)Y0[y];
rxy=((hh-k kk)nh+(L-2)pp xa)/2;
rab=(-hh Dh+(k+1)pp(nw+Transpose[nw])+((k+2)hh+(L-(k+1)(k+2))kk)Y0[y]sa)/2;
ind=Table[(rr[[i,j]]/.{x->1,w->0})/.e,{i,idx},{j,idx}];
left=ind-Join[{Prepend[rxy,rrr]},MapThread[Prepend,{rab,rxy}]];
Map[Factor[Together[#/.(Y0'''[y]->D[e[[2]],y])/.e]]&,left,{2}]]
