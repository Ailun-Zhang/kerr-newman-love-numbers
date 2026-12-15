(* Independent coordinate checks of the residual transport in EXTREME.md. *)
Module[{r,u,y,s,sig,del,m,mass,f,g,gi,n,ix=Range[4],ab={3,4},d,rho,rhob,
    der,div,ma,phi,ff,up,jj,q1,q2,force,proj,op,omega,sg,av,ar,ay,aw,
    par,pz,py,pw,p,h,res,sc,trace,b,bm,outer,inner,reg,aaa,da,mu,mub,gam,gamb,
    tests={},test,rrib,ric,sk,lift2,first,v,w,z,alpha,eta},
  test[name_,expr_]:=AppendTo[tests,name->AllTrue[Flatten[{expr}],(Cancel[Together[#]]===0)&]];
  s=1-y^2; sig=r^2-u^2 y^2; del=r^2-2mass r-u^2;
  n={1,0,0,u s}; f=1-2mass r/sig;
  g={{f,-1,0,-2mass r u s/sig},{-1,0,0,-u s},{0,0,-sig/s,0},
         {-2mass r u s/sig,-u s,0,s(r^2-u^2-2mass r u^2 s/sig)}};
  gi={{u^2 s,-r^2+u^2,0,-u},{-r^2+u^2,-del,0,-u},
          {0,0,-s,0},{-u,-u,0,1/s}}/sig;
  der[x_,i_]:=Switch[i,1,0 x,2,D[x,r],3,D[x,y],4,m x];
  ma={av[r,y],ar[r,y],ay[r,y],aw[r,y]};
  ff=Table[der[ma[[l]],i]-der[ma[[i]],l],{i,ix},{l,ix}];
  up=Map[Cancel,sig gi.ff.gi,{2}];
  jj=Table[Sum[der[up[[i,l]],i],{i,ix}],{l,ix}];
  p={py[r,y],pw[r,y]}; par=Join[{0,0},p];
  h=pz[r,y] Outer[Times,n,n]+Outer[Times,par,n]+Outer[Times,n,par];
  first=Map[Cancel,gi.h,{2}]; lift2=Map[Cancel,first.gi,{2}];
  res=Table[Sum[der[sig first[[i,j]],i],{i,ix}]/sig-
      If[j==3,Tr[D[g,y].lift2]/2,0],{j,ix}];
  sc=res[[ab]]-n[[ab]]res[[1]];
  test["last Ricci component",(res[[1]]/.{py->Function[{a,b},0],pw->Function[{a,b},0]})
                   +D[sig pz[r,y],r]/sig];
  Do[
     d=sg u y; rho=-1/(r-d); rhob=-1/(r+d);
     mu=rho del/(2sig); mub=rhob del/(2sig);
     gam=mu+D[del,r]/(4sig); gamb=mub+D[del,r]/(4sig);
     sk={1,sg/s};
     test["mixed Ricci residual "<>ToString[sg],sk.(sc+D[p,r]+2p/(r+d))];
     inner=-del D[b[r],r]/(2sig)+(2gam-2gamb+mub)b[r];
     outer=-del D[inner,r]/(2sig)+(3gam-gamb+4mu+mub)inner;
     aaa=(D[b[r],r]-(2rho-rhob)b[r])/(2sig);
     reg=(-D[aaa,r]+7rho aaa)/(2sig);
     test["unstrip gravity source "<>ToString[sg],outer+del^2 reg];
     q1=(jj[[1]]+u s jj[[4]])/(r+d); q2=jj[[3]]+sg s jj[[4]];
     force=(s (D[q1,y]+sg u D[q1,r])-sg m q1-(r-d)D[q2,r]-2q2)/Sqrt[s];
     proj=(sg(ff[[2,4]]-u s ff[[2,1]])-s ff[[2,3]])/(Sqrt[s] (r+d));
     op=del D[proj,{r,2}]+(2D[del,r]+2u m)D[proj,r]+D[s D[proj,y],y]+
                     (1-(m-sg y)^2/s)proj;
     test["arbitrary potential off shell "<>ToString[sg],op-force],
     {sg,{-1,1}}];
  Association[tests]
]
