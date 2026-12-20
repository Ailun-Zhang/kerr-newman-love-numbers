(* Charged mixed and pure-cubic maps, real |q|,|w| <=1 and 0<=sigma<=1.
   The polynomial extension includes the boundaries for the sign tests. *)
Module[{q,w,z,rm,sm,ref,dr,ds,p,r,c,t,a,u,v,g,e,pure,bound,detCheck,mins,fmin,co,sign,factorCheck,ex,crit,ratio,eg,w2,test,weights},
 rm={{2(3136+648w^2+(2090q w+119w^2-10024)z),2(440w+(5021w-2090q)z)},
     {5(440w+(2442q-9411w)z),5(912+364w^2+(7192+1691w^2-924q w)z)}};
 sm={{2(1568+444w^2+(39592+1967w^2+10010q w)z),2(-296w+(2991w-2090q)z)},
     {5(-296w+(2376q w^2+4026q+10141w)z),4464+316w^2+(32000+4085w^2-4620q w)z}};

 (* Pure electric octupole on the charged background gives direction {-q,1} on the seed. 
    Use v=-w and t=q^2 only in the rho_2=0 specialization. *)
 {a,r,c,t}=Flatten[rm];
 p=Expand[Resultant[r-q a,t-q c,z]/(-40)/.w->-v]; 
 u=Expand[(t-q c)/5/.w->-v/.z->1];
 ex=Factor/@({r-q a,t-q c}/.w->-q);
 dr=Factor[Resultant[ex[[1]],ex[[2]],z]];
 crit=First[g/.Solve[33345g^2+183599g-214964==0 && 0<g<1,g]];
 eg=8(149+27crit)/(971+657crit);
 ratio=FullSimplify[ex/.{q->Sqrt[crit],z->eg}];
 (* Positive orthant transform proves signs on a closed box. *)
 bound[f_,ql_,qh_,vl_,vh_,sq_,sv_]:=CoefficientList[Cancel[(1+g)^sq (1+e)^sv (f/.{q->(ql+qh g)/(1+g),v->(vl+vh e)/(1+e)})],{g,e}];
 mins={Min[bound[u,0,9/10,0,1,2,2]],Min[bound[u,0,1,0,9/10,2,2]],
       Min[bound[D[p,q],9/10,1,9/10,1,2,4]],Min[bound[D[p,v],9/10,1,9/10,1,3,3]]};
 co={p/.{q->197/200,v->1},p/.{q->1,v->197/200},Max[bound[u,197/200,1,197/200,1,2,2]]};
 test=TrueQ[Min[mins]>0 && Max[co]<0 && (p/.{q->1,v->1})==65340 && ratio=={0,0} && 0<eg<1 &&
       Expand[dr+1320q(-214964+183599q^2+33345q^4)]==0];
 <|"minimum box certificates"->mins,"crossing certificates"->co,
   "q,s,chi for rho2=0"->N[{Sqrt[crit],Sqrt[eg],Sqrt[(1-crit)eg]},16],"test"->test|>]
