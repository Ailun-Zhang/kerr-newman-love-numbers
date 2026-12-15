Module[{Rr,a,c,d,rr,m,ar,sig,S,de,omega,up,du,dd,quad,n0,vh,h,sg,u,v,z,w,nb,nn,bb,Nm,bm,hh,xy,
nt,psi,sh,dj,delta,kap,qq,area,hand,chrono,shoom,alp,lambda,f0,ku,xx,wy,vz,wt,vel,wd,ij,v0},
(* Signature +---. c=cos theta, psi=-i phi. Rr=r+>0, real a, |a|<Rr. *)
 m=(Rr^2+a^2)/(2Rr);d=Rr-m;ar=rr^2+a^2;sig=rr^2+a^2 c^2;S=1-c^2;
 de=rr^2-2m rr+a^2;omega=a/(Rr^2+a^2);
 up=de^2;du=D[up,rr];dd=D[du,rr];quad=3c^2-1;u=I a;
 h[sg_]:=Module[{z=rr-sg u c,w=rr+sg u c,nn,bb,nb,nm,bm},
 nm={1,0,0,-u S};bm={-sg u,0,sig/S,-sg ar};
 nn=up(24quad-48sg u c S/z);
 bb=6S^2(dd-2du/z);
 nb=24 c S(du-up/z-up/w)-6sg u S^2(1/z-1/w)du;
 -(nn Outer[Times,nm,nm]+bb Outer[Times,bm,bm]+nb(Outer[Times,nm,bm]+Outer[Times,bm,nm]))/(48w^2)];
 hh=h[1]+h[-1];
 nt={1,0,0,-I omega};psi={0,0,0,1};
 hand=Factor[Together[nt.hh/.rr->Rr]];
 kap=Factor[Together[D[nt.hh.nt,rr]/.rr->Rr]];
 v0=Rr^2+a^2;v=Rr^2+a^2 c^2;
 dj=v0^2/v(D[nt.hh.psi,rr]/.rr->Rr);
 delta=Together[dj-(dd/.rr->Rr)*u Rr v0^2/2*D[c S^2/v^2,c]];
 qq=hh/.rr->Rr;
 area=Together[-S/v qq[[3,3]]+v/(v0^2 S)qq[[4,4]]];
 sh=Together[I qq[[3,4]]/(v0^2 S/v)-4d^2 a Rr c/v0];
 alp=a/Rr;
 shoom=(1+alp^2)S Exp[2lambda d^2 S]/(alp^2 c^2+Exp[4lambda d^2 S]);
 wt=Together[qq[[4,4]]/v0-(D[shoom,lambda]/.lambda->0)];
 {hand,kap,Factor[delta],area,sh,Factor[wt],Factor[dj]}
]
