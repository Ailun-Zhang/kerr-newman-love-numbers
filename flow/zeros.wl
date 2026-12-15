(* Leading electric mass and electric Maxwell moments for the solid (22)^2 (62) tide. *)
Module[{t,A,B,F,G,v,h,test,beta,u,p,s,z,hy,d1,d2,root,site,H0,h0},
 A=70728+205786t+67515 t^2;
 B=5852968+523864t-659120t^2;
 F=8554+11683t;G=453024-116688t;
 v=Reduce[Factor[A G-F B]>=0&&0<=t<1,t,Reals];
 h=Together[(1-t)A/B];hy=Together[(1-t)F/G];
 d1=Factor[D[A/B,t]];d2=Factor[D[F/G,t]];
 test=FullSimplify[{A>0,B>0,A<B,F>0,G>0,F<G,d1>0,d2>0},0<=t<1];
 {Factor[A G-F B],v,test,Factor[h],Together[A/B/.t->0],Factor[A/B/.t->1],Factor[F/G/.t->1],
   N[Table[{Sqrt[z],Sqrt[h/.t->z],Sqrt[hy/.t->z],Sqrt[A/B/.t->z],Sqrt[F/G/.t->z]},
     {z,{0,1/16,9/25,16/25,1}}],9],
  Factor[D[h,t]],N[Solve[D[h,t]==0&&0<t<1,t,Reals],8]}]
