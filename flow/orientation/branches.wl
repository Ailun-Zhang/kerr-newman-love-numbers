(* The full cubic map, including the octupole self-interaction.
   The proof of the degree uses homotopy and a regular-value count.
   This file checks the local direction of the bifurcation and
   supplies a finite-field certificate that regular parameters are generic. *)
Module[{q,w,x,u,v,p,h,t,r,j,a,b,c,d,form,z,zbar,eqs,jac,vars,common,dir,
        zeta,source,coeff,all,hp,hi,bind,re,sgn,gi,fi,Q,Z,i,k,samples,proof,ff,
        mat,flip,polys,nonzero,red,terms,g,e,local,localAt,kappa},
 r={{2(2090q w x+119w^2 x+648w^2-10024x+3136), -2(2090q x-5021w x-440w)},
    {5(2442q x-9411w x+440w),-5(924q w x-1691w^2 x-364w^2-7192x-912)}};
 j={{2(10010q w x+1967w^2 x+444w^2+39592x+1568),-2(2090q x-2991w x+296w)},
    {5(2376q w^2 x+4026q x+10141w x-296w), -4620q w x+4085w^2 x+316w^2+32000x+4464}};
 form[{g_,e_}]:={(5880+203910x+(160875q^2-156240)x^2)g^3+q x(2600-66170x)g^2 e+
                      (1920+13892x-62927x^2)g e^2,
    5(q x(5265x-1300)g^3+(960+33856x+(32175q^2-24216)x^2)g^2 e+2080q x^2 g e^2+
      (288+100x-4553x^2)e^3)};
 {{a,b},{c,d}}=r;
 (* Left and right nullvectors (d,-b) and (d,-c). *)
 dir=Expand[{d,-b}.form[{d,-c}]];
 proof[poly_]:=Module[{reduce,coeffs,s,l,deg,res},
    reduce[P_,y_,n_]:=Sum[Coefficient[P,y,i] y^i (1+y)^(n-i),{i,0,n}]//Expand;
    deg=Exponent[poly,#]&/@{q,w,x};
    res=Fold[reduce[#1,Sequence@@#2]&,poly,Transpose[{{q,w,x},deg}]];
    coeffs=Last/@CoefficientRules[res,{q,w,x}];
    {deg,Length[coeffs],Min[coeffs]}];
 all=Table[proof[Expand[dir/.{q->i q,w->k w}]],{i,{-1,1}},{k,{-1,1}}];
 (* Complexification uses independent z and zbar. Top terms vanish
    simultaneously at infinity only at a projective common root of form. *)
 z={p,h}; zbar={u,v}; vars=Join[z,zbar];
 red[subs_,prime_]:=Module[{ps,DJ,top},
   ps=Map[Numerator@Together[#]&,Join[2form[z]+(r+j).z+(r-j).zbar,
                        2form[zbar]+(r+j).zbar+(r-j).z]/.subs];
   DJ=Det[Outer[D,ps,vars]];
   top=Resultant[Sequence@@(form[{t,1}]/.subs),t,Modulus->prime];
   {top,GroebnerBasis[Append[ps,DJ],vars,Modulus->prime,MonomialOrder->DegreeReverseLexicographic]==={1},
    PolynomialMod[(form[{1,0}][[1]]/.subs),prime]!=0}];
 samples=Table[red[case,k],{case,{{q->1/3,w->1/2,x->1/2},{q->0,w->0,x->1/5}}},{k,{1009,1013}}];
 kappa=(896/325)(1-3x/4)(1+248x/7);
 local=Together[(12/1625)(8/3)^2 (form[{1,0}][[1]]/.q->0)/112];
 If[And[all==ConstantArray[{{6,8,6},441,2542357949644800000},{2,2}],
        And@@Flatten[Map[{First[#]!=0,#[[2]],#[[3]]}&,samples,{2}]],
        TrueQ[Together[local-kappa]===0],
        TrueQ[Reduce[0<=x<=1&&kappa<=0,x,Reals]===False]],
      {"PASS",4*441,Map[First,samples,{2}]},{all,samples,local,kappa}]
]