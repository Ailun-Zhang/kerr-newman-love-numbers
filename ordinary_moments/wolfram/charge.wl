(* Charged mixed and pure-cubic maps, real |q|,|w| <=1 and 0<=sigma<=1.
   The polynomial extension includes the boundaries for the sign tests. *)
Module[{q,w,z,rm,sm,ref,dr,ds,p,r,c,t,a,u,v,g,e,pure,bound,detCheck,mins,fmin,co,sign,factorCheck,ex,crit,ratio,eg,w2,test,weights},
 rm={{2(3136+648w^2+(2090q w+119w^2-10024)z),2(440w+(5021w-2090q)z)},
     {5(440w+(2442q-9411w)z),5(912+364w^2+(7192+1691w^2-924q w)z)}};
 sm={{2(1568+444w^2+(39592+1967w^2+10010q w)z),2(-296w+(2991w-2090q)z)},
     {5(-296w+(2376q w^2+4026q+10141w)z),4464+316w^2+(32000+4085w^2-4620q w)z}};
 ref={{303w^2-784,-260w},{143w,68(2w^2-15)}};
 dr=Expand[Det[rm]];ds=Expand[Det[sm]];
 pure[g_,e_]:={g ((5880+203910z+(160875q^2-156240)z^2)g^2+q z(2600-66170z)g e+(1920+13892z-62927z^2)e^2),
   5(q z(5265z-1300)g^3+(960+33856z+(32175q^2-24216)z^2)g^2 e+2080q z^2 g e^2+(288+100z-4553z^2)e^3)};
 detCheck=Expand[Det[ref]-24(56-17w^2)(595-101w^2)]==0;
 bound=Join[{dr/.z->0,-dr/.z->1},CoefficientList[ds,z]];
 (* Degree elevation to 2,4 by y -> (s-1)/(s+1), dividing out binomial multiplicities. *)
 weights=Outer[Times,Table[Binomial[2,i],{i,0,2}],Table[Binomial[4,i],{i,0,4}]];
 mins=Table[Min[CoefficientList[Cancel[((1+u)^2 (1+v)^4) (p/.{q->(u-1)/(u+1),w->(v-1)/(v+1)})],{u,v}]/weights],{p,bound}];
 {a,r,c,t}=Flatten[rm];p=Expand[{t,-r}.pure[t,-c]];
 (* Independently tally power-to-Bernstein coefficients on orthants. *)
 co=CoefficientList[p,{q,w,z}];
 fmin=Min[Table[With[{b6=Table[Binomial[6-i,k-i],{k,0,6},{i,0,6}],b8=Table[Binomial[8-i,k-i],{k,0,8},{i,0,8}]},
    Flatten[Table[b6[[l]].(DiagonalMatrix[Table[u^i,{i,0,6}]].co[[All,All,k]].DiagonalMatrix[Table[v^j,{j,0,8}]]).b8[[m]],{l,7},{m,9},{k,7}].Transpose[b6]]],{u,{-1,1}},{v,{-1,1}}]];
 ex={q->1/5,w->1/3};
 crit=First[z/.Solve[(dr/.ex)==0 && 0<z<1,z]];
 eg=({{1,q},{q,1}}.{t,-c}/.ex)/.z->crit;
 ratio=eg[[2]]/eg[[1]];
 test=detCheck && mins=={25829440,48229500,12920096,413281352,2378425500} && fmin==2542357949644800000;
 <|"det N"->detCheck,"five Bernstein minima"->mins,"fold minimum"->fmin,"example s,chi,Ze/Zg"->N[{Sqrt[crit],Sqrt[24crit/25],ratio},15],"test"->test|>]
