(* Independent check of charged.json via the inverse decay matrix.
   Output: r/P in each (Eg,Ee,Wg,We) block, signed pairing/P, signed pairing.
   Evaluate this file in a Wolfram Language kernel. No data are written. *)
Module[{a=1/2,m=3,ls=Range[3,7],bo,im,rot,wt,u,g,lam,x,al,r,J,wp,mu,c},
bo=KroneckerProduct[IdentityMatrix[10],{{5/4,3/4},{3/4,5/4}}];
rot={{0,-1},{1,0}};mu[l_]:=(l+3)!(l-3)!4^l/(Binomial[2l,l]^2 l!^2);
J=DiagonalMatrix[Flatten[Table[mu[l]{1,-1,1,-1},{l,ls}]]];
u=ArrayFlatten[Table[Which[l<n,ConstantArray[0,{4,4}],l==n,IdentityMatrix[4],True,KroneckerProduct[MatrixPower[a rot,l-n],DiagonalMatrix[{(2n+1)(l(l+1)-n(n+1)-2)/(l(l-1)),(2n+1)/l}]]],{l,ls},{n,ls}]];
g=Inverse[J].Transpose[u].J;
c[l_]:=4^l(l+2)!(l-2)!l!^2/((2l+1)!(2l)!)*Product[1+(m^2/k^2-1)a^2,{k,1,l}];
lam=DiagonalMatrix[Flatten[Table[c[l]{1,-(l-1)/(l+2),1,-(l-1)/(l+2)},{l,ls}]]];
x={1-I/2,-2/3+I/3,0,0,0,0,2+I/3,1-I/3,-1/2+2I/3,3/4+I,0,0,0,0,0,0,0,0,0,0};
al=LinearSolve[g,LinearSolve[bo,x]];
r=bo.LinearSolve[u,lam.al];wp=Pi m a Coth[Pi m a/Sqrt[1-a^2]];
{Partition[r,4],Conjugate[x].J.r,N[wp Conjugate[x].J.r,30]}]
