Module[{b,rr,a,Rr,hh,d,y,u,sig,de,S,Y,ar,A0,At,Ap,gtt,gtp,gpp,
 invtt,invtp,invpp,upt,upp,xv,xp,ft,fp,omega,charge,bigA,s0,h0,im0,flx,
 j,Q,c,s,alpha,b0,m0,d0,Dr,Dp,CoM,et0,etn,phin,mn,om,kap,newA,newOm,
 qn,fn,chin,taux,phys,mt,vt,ez,cap,ff,ev,gd,emd,gstar,rot,um,bs},
(* -+++ metric, coordinates t,r,y,phi. Check Maxwell system directly. *)
 S=1-y^2; ar=rr^2+a^2;sig=rr^2+a^2y^2;de=ar-2b rr;Y=(3y^2-1)/2;
 u=de(rr-b);
 At=-(rr Y u-a^2 y^2 S D[u,rr]/2)/sig;
 Ap=-a S(At+y^2 D[u,rr]/2);
 invtt=-(ar^2-a^2 de S)/(de sig);invtp=-2a b rr/(de sig);invpp=(de-a^2 S)/(de sig S);
 ft=Together[D[de(invtt D[At,rr]+invtp D[Ap,rr]),rr]+D[S(invtt D[At,y]+invtp D[Ap,y]),y]];
 fp=Together[D[de(invtp D[At,rr]+invpp D[Ap,rr]),rr]+D[S(invtp D[At,y]+invpp D[Ap,y]),y]];
 bigA=Rr^2+a^2;omega=a/bigA;
 h0={rr->Rr,b->bigA/(2Rr)};
 s0=Together[(At+omega Ap)/.h0];
 im0=Together[(Ap+a S At+a S y^2 D[u,rr]/2)];
 charge=Together[Together[-de(invtt D[At,rr]+invtp D[Ap,rr])]/.h0];
 flx=Together[charge-Rr bigA(D[u,rr]/.h0)D[y S/(Rr^2+a^2y^2),y]/2];
 (* Rational parameterization. Seed b=(R?+a?)/(2R); target M=cb, Q=sb. *)
 b0=bigA/(2Rr); d0=Rr-b0;
 c=(1+hh^2)/(1-hh^2);s=2hh/(1-hh^2);
 m0=c b0;Q=s b0;alpha=a/Rr;
 Dr=(1+c+(1-c)I alpha)/2;Dp=(1+c-(1-c)I alpha)/2;
 CoM=Dr Dp;
 etn=((1-c)+(1+c)I alpha)/(2Dr);
 phin=s(1-I alpha)/(2Dr);
 newA=(m0+d0)^2+a^2;newOm=a/newA;
 qn=Q/(m0+d0+I a);
 fn=1-2m0/(m0+d0+I a);
 chin=2m0 newOm;
 vt=Q(m0+d0)/newA;
 mt=d0+2newOm m0 a+Q vt;
 cap=Together[CoM-newA/bigA];
 ev={Together[etn-fn],Together[phin-qn],Together[mt-m0],Together[chin/(2newOm)-mt],
 Together[qn-vt+I Q newOm],Together[omega/CoM-newOm]};
 gstar=c gd-s emd;rot=2a gstar;bs=s rot/c;
 {ft,fp,s0,im0,flx,SeriesCoefficient[At,{rr,Infinity,-2}],SeriesCoefficient[Ap,{rr,Infinity,-2}],cap,ev,
 Factor[c rot-s bs-2a(gd-Q emd/m0)],Factor[-s rot+c bs]}
]

