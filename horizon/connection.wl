(* Static Gauss connection for j=1,2, rho radial length, p=i m a/d.
   Tests at real d>0, real rho>0, real y, nu approaching integer ell.
   The code never continues a physical angular harmonic. *)
Module[{k,p,j,ell,d,w,cc,rho,n,F,R,B,G,even,chk,num,summary,rr,cut,scale,norm,law,
 factors,x,y,e,m,t,D1,angular,raw,comb,lim,mini,ms,poly,a,L0,op,adj,h,Z,eps,gs,prs,asym},
 F[l_,s_]:=(-1)^s 4^l (l+s)!(l-s)!(l!)^2/((2l+1)!(2l)!);
 B[l_,s_,d_,p_]:= F[l,s]d^(2l+1) Product[1-p^2/k^2,{k,1,l}];
 R[n_,s_,d_,p_]:=(2d)^(2n+1)Gamma[-2n-1]Gamma[n+1+s]Gamma[n+1+p]/
      (Gamma[2n+1]Gamma[s-n]Gamma[p-n]);
 G[l_,s_,d_,p_,rho_]:=B[l,s,d,p](1-p (2Log[2d/rho]+HarmonicNumber[l-s]+HarmonicNumber[l+s]
             -2HarmonicNumber[2l+1]-2HarmonicNumber[2l]+2(EulerGamma+PolyGamma[0,1+p])
             +Sum[2k/(k^2-p^2),{k,1,l}]));
 even[l_,s_,d_,y_]:=B[l,s,d,I y] If[y==0,1,Pi y Coth[Pi y]];
 cc[l_,s_,d_,p_]:=Cancel[(2d)^(2l+1) Product[(s-w+k)(p-w+k),{k,0,2l}]/
              (Product[-2w+k,{k,0,2l}](2l+1)!)]/.w->l;
 chk=Flatten[Table[Together[cc[ell,j,1,p]-p B[ell,j,1,p]],{j,1,2},{ell,j,12}]];
 num[l_,s_,d_,y_,rho_]:=Module[{p=I y,ep=N[10^-34,175],a,b,v,u,g,h},
    a=rho^(-2ep)R[l+ep,s,d,p];b=rho^(2ep)R[l-ep,s,d,p];v=(a+b)/2;u=(a-b)/(2 ep);
    g=N[G[l,s,d,N[p,145],rho],120];h=N[even[l,s,d,y],120];
    {Abs[v+N[p B[l,s,d,p],120]]/(1+Abs[v]),Abs[u-g]/Abs[g],Abs[Re[u]-h]/Abs[h]}];
 summary=Table[num[ell,j,d,y,rho],{j,{1,2}},{ell,{2,3,4,6,9}},{d,{1,3/5}},{y,{0,1/7,-2/3,13/4,19/2}},{rho,{2,13/4}}];
 rr=Max/@Transpose[ArrayReshape[summary,{Times@@Most[Dimensions[summary]],3}]];
 scale=FullSimplify[SeriesCoefficient[B[6,2,Sqrt[1-x^2],6I x/Sqrt[1-x^2]] (6Pi x/Sqrt[1-x^2]) Coth[6Pi x/Sqrt[1-x^2]]/F[6,2],{x,0,2}]];
 (* Two equations for the radial variable x=r-M, p=iam dimensional here. *)
 op[h_,s_,l_,p_]:=(x^2-d^2)D[h,{x,2}]+(2(1+s)x+2p)D[h,x]-(l-s)(l+s+1)h;
 prs=Table[Expand[D[op[Z[x],-j,ell,p],{x,2j}]-op[D[Z[x],{x,2j}],j,ell,p]],{j,1,2}];
 lim=Table[Cancel[((-p F[ell,j]Product[(1+x^2)-p^2/k^2,{k,1,ell}])/.p->m x)
           +m x F[ell,j]Product[1+x^2(1-m^2/k^2),{k,1,ell}]],{j,1,2},{ell,2,10}];
 <|"CollisionIdentities"->Count[chk,0],"Tests"->Times@@Most[Dimensions[summary]],"RelativeErrors"->N[rr,6],
 "Coefficient66"->scale,"Checks"->{AllTrue[chk,#===0&],Max[rr]<10^-58,scale==4719/100+12Pi^2,
   prs=={0,0},AllTrue[Flatten[lim],#===0&]}|>]
