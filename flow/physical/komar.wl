(* Use the Kerr angular-momentum integral on a calibrated buffer sphere.
   M > 0, |a| < M, r > r+, y = Cos[theta], signature -+++.
   The t, r, theta, phi orientation is positive. kappa is a clock shift
   with units of length; it does not denote the surface gravity here. *)
Module[{r,y,m,a,sigma,delta,s,gt,gw,tt,tw,n,density,primitive,j0,
        eps,rate,kappa,clock,logr,aa,nn,full,slope,dj,checks,
        amp,jread,corr,mu,k22,chi,tau,u,mix,tq},
  s=1-y^2;
  sigma=r^2+a^2 y^2;
  delta=r^2-2m r+a^2;
  gt=-2m a r s/sigma;
  gw=s(r^2+a^2)+2m a^2 r s^2/sigma;
  tt=-((r^2+a^2)^2-a^2 delta s)/(delta sigma);
  tw=-2m a r/(delta sigma);
  (* n is the radial derivative of the spin length in the original clock.
     The density is Sigma (d varphi-flat)^(tr). *)
  density=-delta(tt (D[gt,r]+n D[gt,a])+tw (D[gw,r]+n D[gw,a]));
  primitive=2m a^3 y s^2/sigma;
  j0=density/.n->0;
  (* t'=t+kappa ln(r/R). The contravariant tr component is unchanged.
     rate = dJ/dt, clock=t', logr=ln(r/R). *)
  aa=a+eps rate (clock+(2m-kappa)logr)/m;
  nn=eps rate (D[clock+(2m-kappa)logr,logr]+kappa)/m/r;
  full=density/.{a->aa,n->nn};
  slope=Coefficient[D[full,eps]/.eps->0,logr,1];
  dj=rate (2m-kappa);
  jread=Integrate[6 s/8,{y,-1,1}] dj;
  (* The arbitrary symbol amp represents a component of the entire
     first-order wave prior to the growing/decaying split. *)
  corr=Coefficient[D[amp[aa],eps]/.eps->0,logr,1] - jread Derivative[1][amp][a]/m;
  (* Torque cross-check. Use Poisson, gr-qc/0407050, Eq. (244).
     For an equatorial tidal tensor (E1,E2,E3)=(6,1,1) E^2.
     Normalize by M^5 E^2; mu is the monic quadrupole pairing. *)
  mu=5/2 Integrate[s^2,{y,-1,1}];
  k22=-16 I chi (1+3chi^2)/15;
  tau=-2chi (8(1+3chi^2)6-3(4+17chi^2)+15chi^2)/45;
  tq=4mu k22 (3/8)^2/I;
  (* Formal real part of four equatorial projections, before interpreting
     any secular subtraction. u=i chi. *)
  mix=(3/8)^2(-15/16)(1792+56704u^2)/4455+
      (-3/4)(3/8)(-15/16)(-896+5632u^2)/1485+
      (-3/4)^2(5/16)(1568+6032u^2)/1485+
      (3/8)^2(5/16)(896+155072u^2)/1485;
  checks=<|
    "Sphere density" -> (Together[j0-6m a s-D[primitive,y]]===0),
    "Axis boundary" -> (Together[(primitive/.y->1)-(primitive/.y->-1)]===0),
    "Normalization" -> (Integrate[6m a s/8,{y,-1,1}]==m a),
    "Log density" -> (Together[slope - dj D[j0,a]/m]===0),
    "Log integral" -> (Together[jread-dj]===0),
    "Shifted clock" -> (Together[corr]===0),
    "Monic quadrupole" -> (mu==8/3),
    "Torque" -> (Expand[tau-tq]===0 && Expand[tq+8chi(1+3chi^2)/5]===0),
    "Projected sum" -> (Expand[mix-37u^2/8]===0)
  |>;
  <|"Pass"->And@@Values[checks],"Checks"->checks|>
]
