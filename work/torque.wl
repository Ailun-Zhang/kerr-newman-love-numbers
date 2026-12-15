(* Stationary real-pair torque and canonical normalization checks.
   ez along the spin. STF X can denote E_ij or B_ij with real entries.
   The imaginary unit used in physical magnetic multipoles is restored. *)
Module[{sgn,cc,h,prod,mu,z,stf,e1,e2,e3,amp,m1,k,omega,kap,
        h1,torque,known,x1,x2,x3,x4,x5,mass,spin,j,nu,tm,tp,d,bridge,
        Tp,Tm,gravRes,ch,xx,ss,bp,qq,sk,checkPair,checkEM,checkG,checkB,
        checkH,checkSTF,angular,sol,weights,inc,dop,solid31,solid33,mu31,
        mu33,ward,passed},
 h[l_,j_] := (-1)^j 4^l (l+j)! (l-j)! (l!)^2/((2l+1)! (2l)!);
 prod[l_,m_] := Product[1+(m^2/k^2-1) ch^2,{k,1,l}];
 mu[l_,f_] := (2l+1)Integrate[f^2,{z,-1,1}]/2;
 weights={mu[1,Sqrt[1-z^2]],mu[2,z Sqrt[1-z^2]],mu[2,1-z^2]};
 (* For Y, R_+ has d= -i m a h T, R_- has d=+ i m a h T.
    Pair oppositely signed harmonics with the canonical bridge two-form. *)
 bridge[u_,v_] := sgn nu (u[[2]] v[[1]]-u[[1]]v[[2]]);
 Tp={tm,-I m1 spin h1 tm}; Tm={tp,I m1 spin h1 tp};
 checkPair=Expand[(bridge[Tm,I m1 Tp]+bridge[Tp,-I m1 Tm])/2+
                   2 sgn nu m1^2 spin h1 tm tp];
 (* Kerr quadrupole in the convention U=+1/2 X_ij x_i x_j. *)
 stf={{x1,x3,x4},{x3,x2,x5},{x4,x5,-x1-x2}};
 e1=Tr[stf.stf]; e2=(stf.stf)[[3,3]]; e3=stf[[3,3]]^2;
 amp={x4/2-I x5/2,(x1-x2-2I x3)/8};
 angular={z Sqrt[1-z^2],1-z^2};
 checkSTF=Expand[(stf[[3,3]](3z^2-1)/4+
    Sum[angular[[k]](amp[[k]]xx^k+ComplexExpand[Conjugate[amp[[k]]]]xx^-k),{k,1,2}])
    - ({Sqrt[1-z^2](xx+1/xx)/2,Sqrt[1-z^2](xx-1/xx)/(2I),z}.stf.
          {Sqrt[1-z^2](xx+1/xx)/2,Sqrt[1-z^2](xx-1/xx)/(2I),z})/2];
 torque=Expand[-2 mass^5 ch h[2,2] Sum[weights[[k+1]] k^2 prod[2,k]
      ComplexExpand[amp[[k]]Conjugate[amp[[k]]]],{k,1,2}]];
 known=-2 mass^5 ch/45 (8(1+3ch^2)e1-3(4+17ch^2)e2+15ch^2 e3);
 checkG=Expand[torque-known];
 gravRes=Expand[(torque/.{x1->2cc,x2->-cc,x3->0,x4->0,x5->0})+
                   8 mass^5 ch(1+3 ch^2)cc^2/5];
 checkEM=Expand[2 weights[[1]] spin mass^2 h[1,1]prod[1,1](cc/2)^2+
              2 spin mass^2 cc^2/3];
 (* For a real stationary boost [[c,s],[s,c]], c^2-s^2=1. *)
 bp={{cc,ss},{ss,cc}}; sk=DiagonalMatrix[{1,-1}];
 checkB=Expand[Transpose[bp].sk.bp-(cc^2-ss^2)sk];
 (* Derivative of A_H(M,J,Q)=4 pi (2M^2-Q^2+2M sqrt(M^2-Q^2-J^2/M^2)). *)
 d=Sqrt[mass^2-qq^2-j^2/mass^2];
 sol=2mass^2-qq^2+2mass d;
 kap=d/sol; omega=j/(mass sol);
 checkH=Together[kap D[4Pi sol,j]/(8Pi)+omega];
 mu31=mu[3,Sqrt[1-z^2](z^2-1/5)]; mu33=mu[3,(1-z^2)^(3/2)];
 inc={-8ch^2/25,8ch/15,1};
 dop={weights[[1]],weights[[2]],mu31};
 solid31=Factor[2 Sum[dop[[k]]h[k,1]prod[k,1]inc[[k]]^2,{k,1,3}]];
 solid33=Factor[18 mu33 h[3,1]prod[3,3]];
 ward=Expand[{solid31+128(4+9ch^2+75ch^4)/39375,
               solid33+1536(1+8ch^2)(1+5ch^2/4)/875}];
 passed=TrueQ[weights=={2,2/3,8/3} &&
    AllTrue[Flatten[{ward,checkPair,checkSTF,checkG,gravRes,checkEM,checkB,checkH}],#===0&]];
 <|"Passed"->passed,"solid31/33 residuals"->ward,"mu11,mu21,mu22"->weights,
   "one-half flux, angular expansion, Poisson 244, companion, Maxwell, boost, area" ->
   {checkPair,checkSTF,checkG,gravRes,checkEM,checkB,checkH}|>
]
