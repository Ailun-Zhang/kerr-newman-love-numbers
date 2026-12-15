(* Local Lorentz frame: -+++, epsilon_0123=+1, alpha wedge *beta = <alpha,beta> vol.
   Arbitrary real non-null K, arbitrary F or dK, arbitrary trace-free electric and magnetic Weyl parts.
   All polynomial checks are cleared of f denominators. *)
Module[{sig,eps,eps3,el,mag,kvec,kcov,ff,kk,star,dual,uk,vk,grad,omega,
        E0,B0,weyl,pairs,W,DW,psi,Qm,mvec,lvec,nvec,pair,form,tw,
        f0,contract,ee,x0,x1,x2,x3,x4,x5,x6,x7,x8,x9,p0,p1,p2,p3,aa,bb,cc,dd,ii,jj,
        direct,proj,ans,anf,ang,base,aux,fid,field,dc,plus,minus,der,paircheck},
 sig=DiagonalMatrix[{-1,1,1,1}];
 eps=Normal[LeviCivitaTensor[4]];
 eps3=Normal[LeviCivitaTensor[3]];
 kvec={p0,p1,p2,p3};kcov=sig.kvec;f0=-kcov.kvec;
 el={x0,x1,x2};mag={x3,x4,x5};
 field=Table[Which[i==j,0,i==1,el[[j-1]],j==1,-el[[i-1]],True,eps3[[i-1,j-1]].mag],{i,4},{j,4}];
 star[mat_]:=Table[Sum[eps[[a,b,i,j]](sig.mat.sig)[[a,b]]/2,{a,4},{b,4}],{i,4},{j,4}];
 dual=field-I star[field];
 vk=kvec.dual;grad=kvec.field;
 (* f P_i^μ P^-_{μj}: its horizontal part on spatial components is tested below. *)
 base=DiagonalMatrix[{0,1,1,1}];
 aux=vk/.{p1->0,p2->0,p3->0};dc=grad/.{p1->0,p2->0,p3->0};
 fid=Map[Expand,p0^2(field.sig.dual)-Outer[Times,dc,aux]-Outer[Times,aux,dc]+Outer[Times,aux,aux]+base ((dc-aux).aux),{2}][[2;;4,2;;4]];
 E0={{x0,x1,x2},{x1,x3,x4},{x2,x4,-x0-x3}};
 B0={{x5,x6,x7},{x6,x8,x9},{x7,x9,-x5-x8}};
 (* Independent two-form pairs 01,02,03,23,31,12. *)
 pairs={{1,2},{1,3},{1,4},{3,4},{4,2},{2,3}};
 W=ArrayFlatten[{{E0,B0},{B0,-E0}}];
 DW=ArrayFlatten[{{B0,-E0},{-E0,-B0}}];
 pair[xx_,yy_]:=Table[xx[[p[[1]]]]yy[[p[[2]]]]-xx[[p[[2]]]]yy[[p[[1]]]],{p,pairs}];
 lvec={1,1,0,0};nvec={1,-1,0,0}/2;mvec={0,0,1,I}/Sqrt[2];
 paircheck[x_,y_]:=Module[{w,z,q},
     w=pair[x,y];z=-(kcov.x)y+(kcov.y)x;
     q=pair[z,kvec];
     {Expand[f0 (x.field.y)-z.vk],Expand[f0^2(w.W.w)-2 q.(W-I DW).q]}
 ];
 {fid,paircheck[lvec,mvec],paircheck[Conjugate[mvec],nvec]}
]
