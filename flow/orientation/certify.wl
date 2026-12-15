(* Rank and common-ratio tests. All variables are dimensionless. 
   q=Q/M, w=(rho2-q)/(1-q rho2), x=a^2/(M^2-Q^2). *)
Module[{q,w,x,u,v,c,d,k,f,r,j,basis,bs,make,aligned,other,h,detR,detI,
        polynomials,bernstein,lower,flags,g1,g2,test,t,s,z,p,cap,ff,hh,
        Q0,Y,Phi,C2,C3,P20,P22,P31,P33,r2,r3},
 r={{2(2090q w x+119w^2 x+648w^2-10024x+3136), -2(2090q x-5021w x-440w)},
    {5(2442q x-9411w x+440w),-5(924q w x-1691w^2 x-364w^2-7192x-912)}};
 j={{2(10010q w x+1967w^2 x+444w^2+39592x+1568),-2(2090q x-2991w x+296w)},
    {5(2376q w^2 x+4026q x+10141w x-296w), -4620q w x+4085w^2 x+316w^2+32000x+4464}};
 detR=Expand[Det[r]]; detI=Expand[Det[j]];
 polynomials={detR/.x->0,-detR/.x->1,Sequence@@CoefficientList[detI,x]};
 bernstein[p_] := With[{poly=Expand[p/.{q->2u-1,w->2v-1}]},
    Table[Sum[Coefficient[Coefficient[poly,u,c],v,d]
               Binomial[k,c]/Binomial[2,c] Binomial[f,d]/Binomial[4,d],
                {c,0,k},{d,0,f}],{k,0,2},{f,0,4}]];
 bs=bernstein /@ polynomials;
 lower=Min /@ bs;
 basis[t_,n_]:=Table[Binomial[n,k] t^k (1-t)^(n-k),{k,0,n}];
 aligned=Expand[r.{1,w}]; other=Expand[(r-j).{1,w}/2];
 g1=Factor[Resultant[Sequence@@aligned,x]/5280];
 g2=Factor[-Resultant[Sequence@@other,x]/396];
 test=-1<=w<=1&&-1<=q<=1;
 cap=353/368;
 C2=Expand[LegendreP[2,Sqrt[1-Y^2](v+1/v)/2]];
 C3=Expand[LegendreP[3,Sqrt[1-Y^2](v+1/v)/2]];
 P20=Coefficient[Coefficient[C2,v,0],Y,2];
 P22=Simplify[Coefficient[C2,v,2]/(1-Y^2)];
 P31=Coefficient[Simplify[Coefficient[C3,v,1]/Sqrt[1-Y^2]],Y,2];
 P33=Simplify[Coefficient[C3,v,3]/(1-Y^2)^(3/2),-1<Y<1];
 r2=128(14-443x)/4455; r3=-128(44x+7)/1485;
 ff=Expand[(P22^2 r2 (p-I h)+P20 P22 r3 (p+I h))*495/2];
 hh=14-443x-3(7+44x)s;
 flags=<|
   "Degrees" -> (Exponent[detR,x]==2&&Exponent[detI,x]==2),
   "Basis" -> And@@MapThread[Expand[basis[(1+q)/2,2].#1.basis[(1+w)/2,4]-#2]===0&,{bs,polynomials}],
   "Positive coefficients" -> (lower=={25829440,48229500,12920096,413281352,2378425500}),
   "Excluded regions" -> And@@Table[Reduce[test&&p<=0,{q,w},Reals]===False,{p,polynomials}],
   "Neutral limits" -> ((r/.{q->0,w->0})==DiagonalMatrix[{112(56-179x),40(114+899x)}] &&
                          (j/.{q->0,w->0})==DiagonalMatrix[{784(4+101x),16(279+2000x)}]//Simplify),
   "Shared real" -> (Expand[g1-59w^5-780w^3+12488w-q(1904w^4+456w^2-14504)]===0),
   "Shared sectoral" -> (Expand[g2-4841w^5+9324w^3-50848w-q(940w^4+4840w^2-15680)]===0),
   "Monotonicity" -> (Reduce[test&&(D[g1,w]>=0||D[g2,w]<=0),{q,w},Reals]===False),
   "Physical spin" -> (Reduce[test&&(aligned[[1]]/.x->0)<=0||test&&(aligned[[1]]/.x->1)>=0||
                           test&&(other[[1]]/.x->0)<=0||test&&(other[[1]]/.x->1)>=0,{q,w},Reals]===False),
   "Common phase" -> (Reduce[test&&0<=x<=1&&j[[1]].{1,w}<=0,{q,w,x},Reals]===False),
   "Endpoints" -> (Expand[{g1/.w->-1,g1/.w->1,g2/.w->-1,g2/.w->1}-
                 {33(353-368q),-33(353+368q),-165(281+60q),165(281-60q)}]=={0,0,0,0}),
   "Charge signs" -> (Reduce[0<q<1&&((g1/.w->-q)>=0||(g2/.w->0)>=0),q,Reals]===False),
   "Saturation" -> ((g1/.{q->cap,w->-1})==0&&((aligned[[1]]/.{q->cap,w->-1,x->32/37})==0)),
   "Solid harmonics" -> ({P20,P22,P31,P33}=={-3/4,3/8,-15/16,5/16}),
   "Real ellipse" -> (Expand[ff-((56-179x)p+I(28+707x)h)]===0),
   "Simple rank drop" -> ((D[(56-179x)(28+707x),x]/.x->56/179)==-44604),
   "Shape interval" -> (Resolve[ForAll[s,Equivalent[Exists[x,0<x<1&&hh==0],-143/51<s<2/3]],Reals]===True)
 |>;
 If[And@@(TrueQ/@Values[flags]),{"PASS",Length[flags],lower},Select[flags,!TrueQ[#]&]]
]
