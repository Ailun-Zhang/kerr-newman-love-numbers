(* Use Get["checks.wl"]. All polynomials or exact rational identities.
   Dimensions M=1 for the BL source. Here d>0, |alp|<1, horizon verified
   for alp!=0 using analytic continuation to alp=0. *)
Module[{ss,t0,t2,tm2,p,v,u,F3,G3,l0,l2,fn,gr,b0,l2x,x2,yy0,r2,rot,oo,ex,src,proj,y,x,
 S,A,bb,cc,gtt,omega,alp,b,d,M0,a0,R1,gg,hh,kap,ome,JJ,deltaTF,r,gaugeR,gaugef,ap,bp,cp,hp,fp,sp,al,pot,shift,lead},
 ss={0,0,1};t0=DiagonalMatrix[{-1,-1,2}];
 t2=Outer[Times,{1,I,0},{1,I,0}];tm2=Conjugate[t2];
 F3[E_]:=Tr[E.E.E]-(ss.E.ss)Tr[E.E]/2;
 G3[E_]:=Tr[E.E.E]+3(ss.E.ss)Tr[E.E]/2;
 l0=p t0+v t0;l2=p t0+v t2+u tm2;
 (* The Q_0 component is 2/6 times the source derivative. Q_2 is 2/4. *)
 fn[L_]:=Expand[{D[L[l0],p,p,v]/3,D[L[l2],p,v,u]/2}];
 gr={{b0,l2x,x2},{l2x,yy0,r2},{x2,r2,-b0-yy0}};
 rot[h_,E_]:=With[{m={{0,-h[[3]],h[[2]]},{h[[3]],0,-h[[1]]},
                          {-h[[2]],h[[1]],0}}},m.E-E.m];
 oo=Expand[Tr[rot[ss,gr].rot[gr.ss,gr]]+2 F3[gr]];
 ex=Expand[gr.gr.gr-gr Tr[gr.gr]/2-IdentityMatrix[3] Tr[gr.gr.gr]/3];
 (* Projection of the explicit n=7 neutral spin-squared coefficient. *)
 src=-2696 y^6/7+70624 y^4/105-73848 y^2/245+14864/3675;
 proj=Table[Integrate[LegendreP[j,y]src,{y,-1,1}](2j+1)/2,{j,{0,2,4,6}}];
 (* Horizon algebra in the Weyl branch. b=exp(lambda(1-y^2)), b>0. *)
 S=1-y^2; A=-4 alp^2 b^4 S; bb=4(1+alp^2 y^2 b^4);cc=4 alp b^2 S;
 gtt=-A/(b^2 bb);omega=4 d alp/(1-alp^2)-2 d cc b^2/A;
 M0=d(1+alp^2)/(1-alp^2);a0=2 d alp/(1-alp^2);R1=(M0+d)^2+a0^2;
 gg=d^2 bb/(b^2(1-alp^2)^2 S);hh=gtt omega^2;
 kap=d/R1;ome=a0/R1;
 JJ=(alp/(2ome)-d)/(2ome);
 (* Leading incident amplitudes. Terms through first order in al suffice. *)
 fp=alp(1+2 al(x-y)(1+x y));hp=-alp(1+2 al(x+y)(1-x y));
 sp=(3x^2 y^2-x^2-y^2-1)/2;
 ap=(x^2-1)(1+fp hp)^2-S(fp-hp)^2;
 bp=(x(1+fp hp)+1-fp hp)^2+(y(fp-hp)+fp+hp)^2;
 cp=(x^2-1)(1+fp hp)(fp-hp+y(fp+hp))+S(fp-hp)(1+fp hp+x(1-fp hp));
 pot=-(1+2 al sp)ap/bp;
 shift=-4d alp pot/(1-alp^2)-2 d cp/bp;
 lead[v_]:=Together[SeriesCoefficient[Together[D[v,al]/.al->0],{x,Infinity,-2}]];
 (* A meridional coordinate change on leading flat polar components. *)
 deltaTF=2 r gaugeR[r,y]+2 r^2 y gaugef[r,y]/S+2 r^2 D[gaugef[r,y],y]
           -(2 r gaugeR[r,y]-2 r^2 y gaugef[r,y]/S);
 <|"F3 variations"->(fn[F3]=={0,-16}),"G3 variations"->(fn[G3]=={48,0}),
   "F3 aligned"->(Expand[F3[p t0]]==0),"G3 aligned"->(Expand[G3[p t0]]==24p^3),
   "spin descendant"->(oo==0),"Cayley Hamilton"->(ex==ConstantArray[0,{3,3}]),
   "neutral u^2 source projections"->(proj=={-20736/1225,0,1362112/40425,-43136/1617}),
   "indicial derivative"->(D[x(x+1)-6,x]/.x->-3)==-5,
   "Weyl angular velocity"->(Together[omega ome-1]==0),
   "Weyl area density"->(Together[gg hh - R1^2]==0),
   "Weyl kappa"->(Together[d^2/(gg hh)-kap^2]==0),
   "Weyl angular momentum"->(Together[JJ-M0 a0]==0),
   "incident amplitude"->(Together[lead[pot]+3y^2-1]==0),
   "incident rotation"->(Together[lead[shift]+2a0 S]==0),
   "angular gauge"->(Together[deltaTF-2r^2 S D[gaugef[r,y]/S,y]]==0)|>
]


