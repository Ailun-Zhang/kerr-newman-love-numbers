Module[{r,z,ang,ang2,t,s,betaQ,ell,a,lambda,rho,dif,coeff,sol,rr,R,gr,field,del,u0,c0,c1,src,tensor,T,Etest,
nl,nn,ss,Ei,Ui,F3,Lambda,dq,shift,ee,k,g,bc,cBL,cGreen,q0,tf,tf2,delta,evan},
(* n, STF STF angular coefficient for symmetric TT direction. *)
ang=Integrate[(3z^2-1)z^2 2Pi/2,{z,-1,1}]; (* 8pi/15 for Azz=2 *)
ang2=Together[ang/2-4Pi/15];
dif=t(1-t)(2t-1)^2;
rho=t+lambda dif;
coeff=Integrate[dif/(4t(1-t)),{t,0,1}];
sol=Resolve[ForAll[{t,lambda},Implies[0<=t<=1&&-1<=lambda<=1,D[rho,t]>=0]],Reals];
rr=s^4/(1+s^4);
gr=Integrate[(rr/s),{s,0,R},Assumptions->R>0];
field=(4Pi/5)(15/(8Pi)) r^(-3)(Log[r/R]+1/5+coeff lambda);
del=Together[D[field,{r,2}]+2/r D[field,r]-6/r^2 field];
tf={0,0,1};ss=Outer[Times,tf,tf];
nl={1,I,0};nn={1,-I,0};
Ei=g (3ss-IdentityMatrix[3])+a Outer[Times,nl,nl]+k Outer[Times,nn,nn];
F3=Tr[Ei.Ei.Ei]-tf.Ei.tf Tr[Ei.Ei]/2;
dq=Expand[(D[F3,k]/.k->0)/2];
bc=-16/45;
q0=(81662528/2083725+(628/315)(32/15))/4;
cBL=-q0/16;
cGreen=cBL-bc(1/5+coeff lambda);
shift=Together[-16(cGreen+bc (1/5+coeff lambda))-q0];
{ang2,coeff,sol,gr,Limit[Log[1+R^(-4)]/4,R->Infinity],del,dq,q0,cBL,Expand[cGreen],shift}
]
