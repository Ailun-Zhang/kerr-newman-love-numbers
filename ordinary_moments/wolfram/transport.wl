(* Pure-seed propagation, raw-versus-separated counterexample.
   Real spin a, m of either sign. The diagnostic at m=3 sets b=M=1. *)
Module[{mu,dd,ii,gg,gen,kap,a,rules,tests,mat,lower,inv,rev,ag,aw,ah,g3,g4,g5,test,zk,zraw,err},
 mu[n_,m_]:=(n+Abs[m])!(n-Abs[m])!/(2^(-n)Binomial[2n,n] n!)^2;
 dd[j_,l_,n_]:=Which[l<n,0,l==n,1,j==1,(-I a)^(l-n)(2n+1)/(n+1),j==2,(-I a)^(l-n) (2n+1)(l(l+1)-n(n+1)+2)/((n+1)(n+2))];
 ii[j_,l_,n_]:=Which[l<n,0,l==n,1,j==1,(I a)^(l-n)(2n+1)/l,j==2,(I a)^(l-n) (2n+1)(l(l+1)-n(n+1)-2)/(l(l-1))];
 gen[1,n_,t_]:=(1-n t/(n+1))/(1+t);
 gen[2,n_,t_]:=With[{v=(n-1)/(n+1)},(1-v t-v t^2+v n t^3/(n+2))/(1+t)^3];
 kap[n_,m_]:=(n^2-m^2)/((2n-1)(2n+1));
 gg[j_,n_,l_,m_]:=Module[{t},(I a)^(l-n) SeriesCoefficient[gen[j,-l-1,t],{t,0,l-n}] Product[kap[k,m],{k,n+1,l}]];
 inv=And@@Flatten[Table[Expand[Sum[dd[j,l,k]ii[j,k,n],{k,n,l}]]==KroneckerDelta[n,l],{j,1,2},{n,2,17},{l,n,17}]];
 rev=And@@Flatten[Table[Expand[gg[j,n,l,m]-(ii[j,l,n]/.a->-a) mu[l,m]/mu[n,m]]==0,{j,1,2},{n,2,12},{l,n,12},{m,DeleteCases[Range[-n,n],(-1|0|1)]}]];
 mat=Table[Table[(dd[j,l,3]/.a->-a) mu[l,3]/mu[3,3],{l,3,5}],{j,2,1,-1}];
 ag=128(56-179a^2)/4455;aw=-3584a/7425;ah=-3136/2145;
 {g3,g4,g5}=Factor/@{ag+gg[2,3,4,3] I aw+gg[2,3,5,3]ah,aw-I gg[2,4,5,3]ah,ah};
 err=Expand[mat[[1]].{g3,I g4,g5}-ag];
 zk=Sqrt[56/179];zraw=First[a/.Solve[g3==0 && a>0,a]];
 test=inv && rev && err==0 && zraw==Sqrt[2184/6995];
 <|"inverse up to n=17"->inv,"growth against transpose up to n=12"->rev,"extractor coefficient rows at a=1"->(mat/.a->1),
   "raw polynomials ascending in a"->(CoefficientList[#,a]&/@{g3,g4,g5}),
   "raw mass at physical null"->Simplify[g3/.a->zk],
   "raw null, true null, omitting current only"->N[{zraw,zk,First[a/.Solve[g3-16a^2 g5/81==0 && a>0,a]]},13],"test"->test|>]
