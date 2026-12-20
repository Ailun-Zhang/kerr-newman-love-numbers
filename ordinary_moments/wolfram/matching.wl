(* Unit separated incident growing log. Compare the inner-end hypergeometric
   coefficient, direct Jacobi quadrature, outer connection derivative and K.
   d>0, b=1, real subextremal a, m!=0. The logarithm in I_* is real. *)
Module[{trial,examples,checks,tol=10^-35},
 trial[{l_,j_,m_,a_}]:=Module[{n=l-j,d=Sqrt[1-a^2],p=I m a,z,th,h,b,k,u,r,w,delta,inner,edge,deriv,outer,amp,bet,res,integ,both,wp=100},
 z=p/d;th=Pi m a/d;
 h=(-1)^j 4^l (l+j)! (l-j)! (l!)^2/((2l+1)! (2l)!);
 b=h d Product[(d^2-p^2/k0^2),{k0,l}];k=-z b;
 u[w_]=(2d)^n n!(l+j)! JacobiP[n,j+z,j-z,2w-1]/(2l)!;
 integ=2d ((2d)^2 w(w-1))^j Exp[z Log[(1-w)/w]] u[w]^2;
 both[t_?NumericQ]:=If[t==0,0,(integ/.w->t)+2d ((2d)^2 t(t-1))^j Exp[-z Log[(1-t)/t]] u[1-t]^2];
 inner=NIntegrate[both[w],{w,0,1/2},WorkingPrecision->75,AccuracyGoal->48,PrecisionGoal->48,MaxRecursion->70];
 amp=(-1)^(n+1)n!(2d)^n Gamma[l+1+z] Gamma[j-z]/(2l)!;
 edge=N[-(-1)^(j+1)(2d)^(2j+1)u[0]amp(-j+z)/(2l+1),70];
 r[v_]:=(2d)^(2v+1)Gamma[-2v-1]Gamma[v+1+j]Gamma[v+1+z]/(Gamma[2v+1]Gamma[j-v]Gamma[z-v]);
 delta=10^-25;
 outer=(N[r[l+delta],wp]+N[r[l-delta],wp])/2;
 deriv=(N[r[l+delta],wp]-N[r[l-delta],wp])/(2delta);
 bet=N[-2k,70];res=N[b th Coth[th],70];
 {Abs[(outer-k)/k],Abs[(inner-edge)/edge],Abs[(I Sinh[th] inner/Pi-bet)/bet],Abs[(Cosh[th] inner/2-res)/res],Abs[(Re[deriv]-res)/res]}];
 examples={{3,1,3,3/5},{3,2,-3,5/13},{6,2,2,8/17},{2,2,2,-3/5},{4,1,-3,12/13}};
 checks=trial/@examples;
 <|"l j m a"->examples,"max relative error per case"->N[Max/@checks,4],"test"->TrueQ[Max[checks]<tol]|>]
