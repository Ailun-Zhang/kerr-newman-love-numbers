(* Real subextremal seed, u=i a, analytic flat coefficient (b=0) only.
   The ordinary static fields are finite sums, not distributions at complex positions. *)
Module[{u,r,c,z,w,S,n,ell,j,mu,lambda,p,q,t,uu,G,G0,H,J,A,b,phi,H1,grad,sg,op,ode,
        id,axial,dip,plus,minus,tuple,T,radial,g0,sim,rules,x,y,h,north,coeff,m,quad,oct,
        v,spin,z0,hh,hb,expanded,full,part,tm,nrm,check,sp,qu,scale,result,dx,dy,pol,var},
 S=1-c^2;z=r-u c;w=r+u c;G=2(c+mu)A-lambda S H;
 H1=(lambda-2)A;
 full=uu(lambda(lambda-2)H-2u H1/z)+u^2 G(hh-2hb/z)
             -2u((hb-uu/z-uu/w)H1-u(1/z-1/w)G hb);
 part=lambda(lambda-2)H uu-2u H1(hb-uu/w)+u^2 G(hh-2hb/w);
 id=Together[full-part];
 op[p_,L_,m_,s_]:=(r^2-u^2)D[p,{r,2}]+2(u m+(1-s)r)D[p,r]
                         -(L+s)(L-s+1)p;
 radial[L_,m_,s_]:=Module[{v,poly},
    poly=Expand[JacobiP[L-s,s-m,s+m,v]];
    (r-u)^(s-m)(r+u)^(s+m)Expand[u^(L-s)(poly/.v->r/u)/Coefficient[poly,v,L-s]]];
 tuple=Flatten[Table[Expand[op[radial[ell,m,j],ell,m,j]],{j,1,2},{ell,j,15},{m,-1,1}]];
 (* Field or normalized angular derivative on the north axis. *)
 north[L_,m_]:=Module[{v=radial[L,m,2]},
   Cancel[(v-2u (m-Abs[m])/(L(L+1))(D[v,r]-v/(r+u)))/
    ((r+u)^2 If[m==0,1,r+m u])]];
 axial=Flatten[Table[With[{b=north[ell,m]},
   {PolynomialQ[b,{r,u}],Exponent[b,r]===ell-Abs[m],(b/.r->u)===0||Expand[b/.r->u]===0,
    PolynomialRemainder[Expand[b],(r-u)^(2-Abs[m]),r]===0}],{ell,2,16},{m,-1,1}]];
 dip=Flatten[Table[PolynomialRemainder[Cancel[radial[ell,0,1]/(r+u)],r-u,r],{ell,1,16}]];
 (* Sign and normalization. Use real physical potentials, then take the two separate analytic parts. *)
 quad=(3z0^2-x^2-y^2-z0^2)/2;
 oct=(x+I y)(z0^2-(x^2+y^2+z0^2)/5);
 grad[f_]:=(D[f,#]& /@{x,y,z0})/.{x->0,y->0,z0->u};
 result={id,Count[tuple,0],Length[tuple],Count[axial,True],Length[axial],Count[dip,0],
    grad[quad],grad[oct],And[id===0,AllTrue[tuple,#===0&],And@@axial,AllTrue[dip,#===0&],
      grad[quad]=={0,0,2u},Expand[grad[oct]]==4u^2{1,I,0}/5]};
 result]
