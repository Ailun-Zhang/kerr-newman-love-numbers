(* Exact tests for the angular purity of a stationary mass octupole.
   y=(a/M)^2. The complex factor eta uses the point-source m=3 weight.
   The differentiated peak is defined only at nonzero response. *)
Module[{y,e,v,r,s,t,f20,f22,f31,f33,rows,p,a,b,c,amp,phase,mix,local,
        gap,slope,positive,negative,real,imag,cond,tests,flags,rr,ii,h},
 {f20,f22,f31,f33}={-3/4,3/8,-15/16,5/16};
 rows={
  (1568-6032y)f20^2 f33 e v^3/1485,
  (896-155072y)f22^2 f33 e v^3/1485,
  -128(7+44y)f20 f22 f31 v/1485,
  128(14-443y)f22^2 f31/(4455v)};
 a=56(1-25y)e; b=42+264y; c=443y-14;
 p[z_]:=a z^2-b z+c;
 gap=(179y-56)/(1400y-56);
 slope=1221/(56(25y-1)^2);
 positive=Expand[p[1]];negative=Expand[p[-1]];
 cond=0<y<1 && 0<=e<=1;
 (* Derivative at a phase t=Re t + i Im t, using p(t)/v. *)
 amp=r+I s; t=rr+I ii;
 mix=amp t^2-b t+c;
 phase=3amp t^2-b t-c;
 local=3(r^2+s^2)+b^2-c^2-4b Re[amp t]+2c Re[amp t^2];
 tests={
  264 v Total[rows]-p[v^2],
  (Total[rows]/.{v->1,e->1})+37y/8,
  p[1]/.e->gap, D[gap,y]-slope,
  (gap/.y->81/100)-809/9800,(gap/.y->1)-41/448,
  (p[-1]/.e->1)-84+693y,
  (negative/.y->1)-735+1344e,
  (positive/.y->1)-123+1344e,
  Last[PolynomialReduce[Expand[ComplexExpand[Re[phase Conjugate[mix]]-local]],
                        {rr^2+ii^2-1},{rr,ii,r,s,y}]],
  (3h^2+b^2-c^2+4b h+2c h)-(b+c+h)(b-c+3h),
  ((b-c+3a)/.e->-gap/3),
  ((b-c+a)/.e->-gap)
 };
 flags={
  Reduce[cond&&positive>0&&(!(y>56/179&&c>b+Abs[a])),{y,e},Reals]===False,
  Reduce[cond&&negative<0&&(!(c>0&&-a>b+c)),{y,e},Reals]===False,
  Reduce[cond&&positive==0&&negative==0,{y,e},Reals]===False,
  Reduce[cond&&positive>0&&e>=41/448,{y,e},Reals]===False,
  Reduce[cond&&negative<0&&e<=35/64,{y,e},Reals]===False,
  Reduce[0<y<1 && (negative/.e->1)==0,y,Reals]===(y==4/33)
 };
 If[AllTrue[tests,Together[#]===0&]&&And@@flags,
    {"PASS",Length[tests],Length[flags]},Failure["Shape",<|"values"->Factor[tests],"regions"->flags|>]]
]