(* Independent Schwarzschild check. M=b=1, x>1, -1<y<1.
   Generate the unique static 2 x 3 -> 3 radial kernel with a balanced
   axisymmetric Weyl family, then project on 22 x 31 -> 33 by SO(3).
   Potential sign is U_Weyl=Log[-g_tt]/2 and xi=-Tanh[U_Weyl].
   p_i and q_i are old-coordinate shifts in X,Y from x,y respectively. *)
Module[{x,y,f,s,d,z,rho2,p2,p3,q2,q3,t2,t3,c3,k2,k3,k23,ky,kx,u2,u3,uz2,uz3,uz0,ur2,ur3,ur0,h2,h3,xi2,xi3,ik,
shift,kc,source23,q23,p23,t23,xi23,a30,a33,c0,cm,pr,kerr,linear,e,h,xx,yy,kk,extract,angular,raw,cl,test},
f=x^2-1;s=1-y^2;d=x^2-y^2;z=x y;rho2=f s;
u2=-2/3(z^2-rho2/2-1);u3=-2/5(z^3-3z rho2/2-z);
ur0=x/(f d);uz0=y/d;ur2=2/3;uz2=-4 z/3;ur3=6 z/5;uz3=(-6 z^2+3rho2+2)/5;
ky[r_,v_,rr_,vv_]:=Factor[2(-f y (rho2 r rr-v vv)+x rho2(r vv+v rr))];
kx[r_,v_,rr_,vv_]:=Factor[2(x s (rho2 r rr-v vv)+y rho2(r vv+v rr))];
ik[t_]:=With[{h=Integrate[t,y]},Factor[h-(h/.y->1)]];
k2=ik[ky[ur0,uz0,ur2,uz2]];k3=ik[ky[ur0,uz0,ur3,uz3]];k23=ik[ky[ur2,uz2,ur3,uz3]];
q2=Factor[s Integrate[Cancel[-k2/s],y]];q3=Factor[s (Integrate[Cancel[-k3/s],y]+c3)];
p2=Cancel[f y/(x s)q2];p3=Cancel[f y/(x s)q3];t2=-f/x^2 u2;t3=-f/x^2 u3;
xi2=Factor[t2-p2/x^2];xi3=Factor[t3-p3/x^2];
h2=y^2-1/3;h3=y^3-3y/5;
c3=First[c3/.Solve[Integrate[Expand[y xi3],{y,-1,1}]==0,c3]];
shift[g_,p_,q_]:=Factor[p D[g,x]+q D[g,y]];
kc=Factor[k23+shift[k3,p2,q2]+shift[k2,p3,q3]];
source23=Factor[-kc+k2 k3-s/f D[p2,y]D[p3,y]-2y/s (q2 D[q3,y]+q3 D[q2,y])-(2/s+8y^2/s^2)q2 q3];
q23=Cancel[s Integrate[Cancel[source23/s],y]];
p23=Cancel[f y/(x s)q23+f/(x s)q2 q3+2y/s (p2 q3+p3 q2)-p2 p3/x];
t23=-2f/x^3 u2 u3;
xi23=Factor[t23+shift[t2,p3,q3]+shift[t3,p2,q2]-p23/x^2+2p2 p3/x^3];
pr[v_,h_]:=Cancel[Integrate[Expand[v h],{y,-1,1}]/Integrate[h^2,{y,-1,1}]];
a30=pr[xi23,h3];c0=pr[h2 h3,h3];cm=pr[(y^2-1/5)s^2,s^2];
a33=Expand[a30 cm/c0];
kerr=Factor/@{D[k2,x]-kx[ur0,uz0,ur2,uz2],D[k3,x]-kx[ur0,uz0,ur3,uz3],D[k23,x]-kx[ur2,uz2,ur3,uz3]};
linear=Factor/@{xi2/h2-f(1+x^2)/x^2,xi3/h3-f(5x^4-1)/(5x^3),Integrate[Cancel[s D[p3,y]+f D[q3,x]],{y,-1,1}]};
xx=x+e p2+h p3+e h p23;yy=y+e q2+h q3+e h q23;kk=e k2+h k3+e h kc;
(* Independent pullback of both angular components through the mixed coefficient. *)
extract[v_]:=Factor/@(( {D[v,e],D[v,h],D[v,e,h]} /. {e->0,h->0}));
angular=Join[extract[(xx^2-1)(1-yy^2)-f s],extract[Exp[2kk](D[xx,y]^2+(xx^2-1)D[yy,y]^2/(1-yy^2))-f/s]];
raw=SeriesCoefficient[a33,{x,Infinity,4}];
cl=SeriesCoefficient[a30,{x,Infinity,-4}]/c0;
test=TrueQ[Union[Join[angular,linear,kerr]]=={0}&&raw==84/275&&cl==-43/2];
<|"Weyl quadrature residuals"->kerr,"pure legs and no polar dipole residual"->linear,
  "angular pullback residuals"->angular,"CG projections"->{c0,cm},"scalar reduced top"->cl,
  "22,31 radial coefficients for powers 4,2,0,-2,-4"->Table[SeriesCoefficient[a33,{x,Infinity,n}],{n,-4,4,2}],"test"->test|>]
