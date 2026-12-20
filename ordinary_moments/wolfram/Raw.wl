(* Independent exact checks for raw-to-raw ordinary conversion.
   Harmonics H with no Condon-Shortley sign. u=i a. *)
BeginPackage["RawHertzOperatorChecks20261220`"];
Begin["`Private`"];
allzero[v_]:=And@@(TrueQ[Together[#]===0]&/@Flatten[{v}]);
sig=x^2-u^2 y^2; del=x^2-u^2; ss=1-y^2;
laplace=allzero[sig/(del ss)-1/ss-u^2/del];
rule={g''[x]->((n(n+1)+m^2 u^2/del)g[x]-2 x g'[x])/del,
      h''[x]->((n(n+1)+m^2 u^2/del)h[x]-2 x h'[x])/del};
flux=allzero[D[del(g'[x]h[x]-g[x]h'[x]),x]/.rule];
normal=allzero[Expand[(del(D[x^n,x]x^(-n-1)-x^n D[x^(-n-1),x]))/.n->5]-
                 11(1-u^2/x^2)];
kappa[l_]:=(l^2-m^2)/((2l-1)(2l+1));
ladder=allzero[{kappa[l]-(l^2-m^2)/(2l-1)^2*(2l-1)/(2l+1),
                2(l+1)+l(l+1)-(l+1)(l+2)}];
(* Direct angular differential checks, rather than just ladder algebra *)
p[l_]:=Binomial[2l,l]/2^l;
ph[l_,a_]:=If[l<a,0,D[LegendreP[l,y],{y,a}](l-a)!/(p[l]l!)];
angular=And@@Flatten[Table[With[{v=ph[l,a],d=kappa[l]/.m->a},
  allzero[{y v-ph[l+1,a]-d ph[l-1,a],
         ss D[v,y]-a y v+l ph[l+1,a]-(l+1)d ph[l-1,a]}]],{l,2,10},{a,2,l}]];
(* Highest-angular f_v from S2 evaluated at reflected *parameter*
   v=-l-1 in the polynomial coefficients. No continuation of a physical mode. *)
lam[k_]:=k(k+1);
dec1[v_,r_]:=(2v+1)/(v+1);
dec2[v_,r_]:=(2v+1)(lam[v+r]-lam[v]+2)/((v+1)(v+2));
grow1[n_,l_]:=(2n+1)/l;
grow2[n_,l_]:=(2n+1)(lam[l]-lam[n]-2)/(l(l-1));
reflectedIndex=allzero[{j-(-l-1)-1-(j+l),lam[-l-1]-lam[l],
  (2n+1)/(2l+1)dec1[-l-1,l-n]-grow1[n,l],
  (2n+1)/(2l+1)dec2[-l-1,l-n]-grow2[n,l]}];
(* Verify both all-degree inverse telescoping identities *)
pole[k_]:=k((lam[l]-k^2)(k^2-lam[n])+lam[l]+lam[n]-k^2-2);
telescoping=allzero[{k+(k+1)-(2k+1),
 pole[k]+pole[k+1]-(2k+1)(lam[l]-lam[k]-2)(lam[k]-lam[n]+2),
 pole[n+1]-(n+1)(n+2)(lam[l]-lam[n]-2),
 pole[l]-l(l-1)(lam[l]-lam[n]+2)}];
(* Direct low-degree check in E3,W4 for Maxwell m=3, including wrong sign. *)
mu[l_,m_]:=(l+m)!(l-m)!/(p[l]^2 l!^2);
j2=-DiagonalMatrix[{mu[3,3],mu[4,3]}];
d2={{1,0},{-7a/4,1}};
t2=Simplify[Inverse[j2].Transpose[d2].j2];
applied=Simplify[t2.{1,4/a}];
wrong=Simplify[(t2/.a->-a).{1,4/a}];
sym=Simplify[j2.d2.DiagonalMatrix[{-v3,-v4}].t2];
posCheck=allzero[{sym-Transpose[sym],sym-Transpose[t2].j2.DiagonalMatrix[{-v3,-v4}].t2}];
summary=<|"Laplace"->laplace,"Wronskian"->flux,"leading example"->normal,
 "ladder"->ladder,"Legendre checks"->angular,"generating"->reflectedIndex,
 "inverse"->telescoping,"weighted congruence"->posCheck,
 "full support"->First[applied],"wrong sign"->First[wrong]|>;
End[];
EndPackage[];
RawHertzOperatorChecks20261220`Private`summary
