(* Independent normalization of the inner branch and of the exterior log.
   l >= j = 1 or 2, d > 0, z = i a m/d, a m real and nonzero.
   The variable t=(x+d)/(2d) goes from 0 to 1 between the horizons. *)
Module[{l,j,n,k,t,z,d,y,u,f,h,a,ode,op,norm,mon,at0,wr,eq,
   checks,raw,far,proj,sig,amp,ref},
  (* Differential identity for arbitrary F. *)
  op[f_]:=(y^2-d^2) D[f,{y,2}]+2((j+1)y+d z) D[f,y]-(l-j)(l+j+1) f;
  wr=u[y]f'[y]-u'[y]f[y];
  eq=Expand[(y^2-d^2)D[wr,y]+(2(j+1)y+2d z)wr-u[y]op[f[y]]+f[y]op[u[y]]];
  (* Strip Gamma[j+1-z] Gamma[j+1+z] from the norm; compare the sum of
     exact beta integrals of the polynomial with the Jacobi norm. *)
  checks=Flatten[Table[
    n=l-j;
    h=Expand[Sum[Binomial[l+z,k]Binomial[l-z,n-k](-1)^(n-k)(1-t)^(n-k)t^k,
         {k,0,n}]/Binomial[2l,n]//FunctionExpand];
    h=Collect[h,t,Cancel];
    ode=Expand[t (t-1)D[h,{t,2}]+((j+1)(2t-1)+z)D[h,t]-n(l+j+1)h];
    raw=Sum[Coefficient[Expand[h^2],t,k]Pochhammer[j+1-z,k]/Pochhammer[2j+2,k],{k,0,2n}];
    mon=Factorial[n]Factorial[l+j]Factorial[2j+1]/(Factorial[2l]Factorial[2l+1]);
    norm=mon Product[k^2-z^2,{k,j+1,l}];
    (* Independent check from the nonintegral Frobenius branch in the Gauss formula.
       Strip (2d)^(2l+1) Gamma[l+1+z] Gamma[l+1-z] throughout. *)
    at0=h/.t->0;
    amp=(-1)^(n+1)Factorial[n]/(Factorial[2l]Product[k-z,{k,j,l}]);
    ref=(-1)^j (z-j) at0 amp/(2l+1);
    (* Far log from differentiating the full Wronskian. In the large-x expansion
       use R=1/t, where (1-R)^(j+z) multiplies the squared polynomial. *)
    far=-Sum[Coefficient[Expand[h^2],t,k](-1)^(k+2j+1)Binomial[j+z,k+2j+1],{k,0,2n}];
    proj=(-1)^j mon z Product[k^2-z^2,{k,1,l}]/Factorial[2j+1];
    {Cancel[Coefficient[h,t,n]-1], Cancel[ode],
     Expand[FunctionExpand[raw-norm]],Cancel[ref-(-1)^j mon/Factorial[2j+1]],
     Expand[FunctionExpand[far-proj]]}, {j,1,2},{l,j,9}]];
  sig=FullSimplify[{(Exp[-a]-Exp[a])/(2 Pi I)-I Sinh[a]/Pi,
        (Exp[-a]+Exp[a])/4-Cosh[a]/2,
        (Pi Coth[a]/(2I)) I Sinh[a]/Pi-Cosh[a]/2},Assumptions->Element[a,Reals]&&a!=0];
  <|"Wronskian identity"->eq,"Jacobi and Gauss tests"->{Count[checks,0],Length[checks]},
    "Two paths"->sig,"Pass"->AllTrue[Join[{eq},checks,sig],#===0&]|>]
