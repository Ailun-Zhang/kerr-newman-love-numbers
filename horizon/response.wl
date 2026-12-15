(* Kerr g0,g2, m=2, real d=Sqrt[M^2−a^2]>0. The response
   includes only the resonantly forced connection, in the stated basis.
   h is an arbitrary real part of the digamma and length combination.
   ell in the harmonic sums has been fixed, not continued in the source. *)
Module[{m,a,d,b2,y,g0,g2,omega,res,L0,cp,dp,lead,c,dv,cp0,d0,
       coeff,k,l,s,F,w,sm,gg,ev,low,odd,u,x,deg,q,j,real,imag,dim,p},
 y=2a/d;
 b2=8d^5(1+y^2)(1+y^2/4)/15;
 L0=-HarmonicNumber[4]-2HarmonicNumber[5]+2s+2/(1+y^2)+4/(4+y^2);
 (* Re[(2 i M)(omega−4 a g0) d R] where Im dR=−B y L0. *)
 res=Expand[2m (omega-4a g0)b2 y L0];
 cp=Cancel[(Coefficient[res,g0]/3)/(-16m^5 a^2)];
 dp=Cancel[(Coefficient[res,omega]/3)/(8m^5 a)];
 lead=8/45 (1+3a^2/m^2)L0;
 c=Cancel[Together[cp/lead]-1];
 dv=Cancel[2dp-cp];
 cp0=cp/.{d->m,a->0};
 d0=dp/.{d->m,a->0};
 (* Generic projected pole in the inertial quadrupole *)
 gg= -(16/45)(1-q^2+3x^2)(1+q^2/4);
 ev=8/45(1+3x^2);
 {Factor[Numerator[Together[c]]/.d->Sqrt[m^2-a^2]],dv,
  Factor[cp0],Factor[d0],Factor[cp0/.s->0],Factor[d0/.s->0],
  D[cp0,s]+(gg/.{q->0,x->0}),Factor[-2ev-(gg/.q->0)]}]
