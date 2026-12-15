(* Chiral Ernst dictionary and recentering, both m=+/-1. Units retain a.
   Strip sqrt(S) exp(m psi). The neutral flat spin-2 Hertz map is built
   from its vv component, with no projection coefficients supplied. *)
Module[{rr,yy,spin,u,s,hh,rad,grav,em,cart,tail,cases,zz,cc,ss,xx,p0,
        g1,e1,g3,e3,boost,inc,force,dip,translation,mass,electric,aa,bb,
        shift,waves,raw,center,paired,check,checks,mu,mucheck},
 u=I spin; s=1-yy^2;
 hh[1]=1;hh[2]=yy;hh[3]=yy^2-1/5;
 rad[l_,m_,j_,grow_]:=Module[{p,n,c,k,pow,val,fac},
     p=If[grow,l+j,j-l-1];n=If[grow,p,3-l];
     c[-1]=0;c[0]=1;
     Do[k=p-h;
       fac=k(k-1)+2(1-j)k-l(l+1)+j(j-1);
       c[h]=Factor[(u^2(k+2)(k+1)c[h-2]-2 u m(k+1)c[h-1])/fac],
       {h,1,n}];
     val=Sum[c[h]rr^(p-h),{h,0,n}];
     If[grow && Expand[(rr^2-u^2)D[val,{rr,2}]+(2u m+2(1-j)rr)D[val,rr]-
          (l(l+1)-j(j-1))val]=!=0,Abort[]];
     val];
 grav[l_,m_,pol_,grow_]:=Module[{p,lam,chg,pair},
    p=rad[l,m,2,grow];lam=l(l+1);
    chg[e_]:=Module[{z,w,h,jm,g,nn,nb,bb,f},
      z=rr-e u yy;w=rr+e u yy;h=hh[l];jm=s D[h,yy]-yy h+e m h;
      g=2(yy+e m)jm-lam s h;
      nn=(lam (lam-2)h-2e u (lam-2)jm/z)p;
      nb=(D[p,rr]-p/z-p/w)(lam-2)jm-e u (1/z-1/w)g D[p,rr];
      bb=(D[p,{rr,2}]-2D[p,rr]/z)g;
      f=If[pol==1,1,I e];
      Factor[f(nn-2e u nb+u^2 bb)/(w^2 lam(lam-2))]];
    pair={chg[1],chg[-1]};
    Factor /@ {(pair[[1]]+pair[[2]])/2,(pair[[1]]-pair[[2]])/(2I)}];
 em[l_,m_,pol_,grow_]:=Module[{p,lam,chg,pair},
    p=rad[l,m,1,grow];lam=l(l+1);
    chg[e_]:=Factor[If[pol==1,1,I e](p hh[l]-e u(s D[hh[l],yy]-yy hh[l]+e m hh[l])D[p,rr]/lam)/(rr+e u yy)];
    pair={chg[1],chg[-1]};
    Factor /@ {(pair[[1]]+pair[[2]])/2,(pair[[1]]-pair[[2]])/(2I)}];
 cart[l_,m_]:=(rr+m u) Switch[l,1,1,2,rr yy,3,(rr yy)^2-(rr^2-u^2 s)/5];
 tail[l_,m_]:=cart[l,m]/(rr^2-u^2 s)^(l+1/2);
 cases[m_]:=Module[{g,e,gr,er,g0,e0,dg,de,higher},
    g=grav[3,m,1,True]+16spin/15 grav[2,m,2,True];
    e=em[3,m,1,True]+8spin/15 em[2,m,2,True]-8spin^2/25 em[1,m,1,True];
    gr=Factor/@(g-{cart[3,m]+4spin^2/5 cart[1,m],0});
    er=Factor/@(e-{cart[3,m],0});
    g0={grav[3,m,1,False],grav[2,m,2,False]};
    e0={em[3,m,1,False],em[2,m,2,False],em[1,m,1,False]};
    dg=g0[[All,1]]-{1,10spin/3}tail[3,m];
    de=e0[[All,1]]-{1,5spin/3,-3spin^2}tail[3,m]-{0,0,tail[1,m]};
    higher=(Factor[Normal[Series[#,{rr,Infinity,4}]]]&/@Join[dg,de]);
    Flatten[{gr,er,higher}]];
 (* Vary the position of the background monopole and spin quadrupole
    along X. Strip the transverse direction cosine. *)
 p0=1/Sqrt[xx^2+zz^2]-spin^2(3zz^2/(xx^2+zz^2)-1)/(2(xx^2+zz^2)^(3/2));
 translation=FullSimplify[(-D[p0,xx]/Sqrt[s]/.{xx->rr Sqrt[s],zz->rr yy})-
            (1/rr^2-15spin^2(yy^2-1/5)/(2rr^4)),Assumptions->rr>0&&-1<yy<1];
 (* General physical columns in the boosted chart. cc=M/b, ss=Q/b.
    Remove the induced physical electric dipole using an independent
    Maxwell solution. Gauge and spatial angular axes are held fixed. *)
 boost={{cc,ss},{ss,cc}};
 {aa,bb}={cc mass-ss electric,cc electric-ss mass};
 dip=-4/5 spin^2 (ss/cc) aa;
 inc=Factor/@(boost.{4spin^2 aa/5,dip});
 force=PolynomialRemainder[Numerator[Together[inc[[1]]-
      4spin^2(mass-ss/cc electric)/5]],cc^2-ss^2-1,ss];
 (* g1 is an arbitrary seed mass dipole. g3 and e3 are the decays
    at the seed mass center. Translate, boost and recenter. *)
 shift=15spin^2/2;
 raw=boost.{g3-shift g1,e3};
 center=raw+shift {1,ss/cc} (boost.{g1,e1})[[1]];
 paired=aa g3-bb e3-75/8 dip e1;
 check=Factor[{mass,-electric}.center-paired];
 mu[l_]:=(2l+1) Integrate[s hh[l]^2,{yy,-1,1}]/2;
 mucheck=Factor/@{mu[1]/mu[3]-75/8,16mu[2]/(15mu[3])-10/3,
      8mu[2]/(15mu[3])-5/3,8mu[1]/(25mu[3])-3};
 waves=Table[cases[m],{m,{-1,1}}];
 checks=Flatten[{waves,translation,force,inc[[2]],check,mucheck}];
 <|"wave residuals"->waves,"translation"->translation,
   "force and electric residuals"->{force,inc[[2]]},
   "center and signed pairing"->check,"angular weights"->mucheck,
   "Passed"->AllTrue[checks,#===0&]|>
]
