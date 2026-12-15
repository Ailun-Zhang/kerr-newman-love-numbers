(* Equality of the normalized extremal transverse response and the radial log.
   p=i a m, real a*m nonzero. N=l-j. Use a counterclockwise contour. *)
Module[{l,j,k,n,i,q,p,d,x,s,G,B0,coef,ds,dc,H,res1,res2,res3,res4,Istar,
        trace,rg,Q,T,asym,rat,a,h,L,b,pp,pn,ta,co,dens,diff,z,v,op,f,gv,X,ps,w,S0,
        alpha,det,zeta,nu,sig,ll,jj,nm,c1,r,group},
 B0[l_,j_,p_,d_]:=2p(-1)^j 4^l(l+j)!(l-j)!/((2l+1)!(2l)!) Product[i^2 d^2-p^2,{i,1,l}];
 (* monic decay after l-j+1 derivatives *)
 dc[l_,j_]:=(-1)^(l-j+1)(2l+1)!/(l+j)!;
 ps[l_,j_]:=(2l+1)(l-j)!;
 dens[l_,p_,d_]:=-2^(2l+1)Product[p+i d,{i,-l,l}]/(2l+1)!;
 res1=Flatten[Table[Expand[ps[l,j]dens[l,p,d]-dc[l,j]B0[l,j,p,d]],{j,{1,2}},{l,2,19}]];
 (* Independently expand (t-d)^(l+p/d)(t+d)^(l-p/d) at infinity. *)
 res2=Table[
   Expand[Sum[Product[-l d-p+i d,{i,0,k-1}]/k! *
    Product[l d-p-i d,{i,0,2l-k}]/(2l+1-k)!,{k,0,2l+1}]-dens[l,p,d]],{l,2,14}];
 (* Residue of x^-1 Exp[-s/x] Borel[Y](s) at s=−2p. *)
 res3=Flatten[Table[
   With[{v=SeriesCoefficient[ps[l,j]/(2p x)Exp[-(z-2p)/x](z/(2p))^(-2l-2),{z,0,-1}]},
   Cancel[x^(2l+2)Exp[-2p/x] v-dc[l,j]B0[l,j,p,0]]],{j,{1,2}},{l,2,10}]];
 (* Four independently parametrized radial equations. *)
 op[v_,j_,l_]:=(x^2-d^2)D[v,{x,2}]+(2(j+1)x+2p)D[v,x]-(l-j)(l+j+1)v;
 res4=Flatten[Table[
    Expand[D[op[f[x],j,l],{x,l-j}]-op[D[f[x],{x,l-j}],l,l]],{j,1,2},{l,2,16}]];
 group={res1,res2,res3,res4};
 {({Length[#],Count[#,0]}& /@ group),AllTrue[Flatten[group],#===0&]}]
