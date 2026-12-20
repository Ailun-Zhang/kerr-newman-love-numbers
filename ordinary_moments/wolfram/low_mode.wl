(* Independent angular-gauge countercheck from the 3D Einstein equations.
   x>0 in the matching annulus, -1<y<1, azimuth phi real.
   The leading term at one power of b only needs the static equations.
   phi potential = ArcTanh[xi], Ric = 2 d(phi) d(phi), Laplacian(phi)=0.
   h is an additive metric variation in the angular metric prescription. *)
Module[{x,y,ph,ss,coord,g,gi,conn,harm,metric,dr,dm,source,err,ff,gg,bb,hh,hf,hg,hfg,ansatz,vars,poly,sol,checks,residual,ell3,pair,rot,alpha,bet,ax},
 ss=1-y^2; coord={x,y,ph};
 g=DiagonalMatrix[{1,x^2/ss,x^2 ss}]; gi=Inverse[g];
 conn=Table[Sum[gi[[i,l]](D[g[[l,k]],coord[[j]]]+D[g[[l,j]],coord[[k]]]-D[g[[j,k]],coord[[l]]])/2,{l,3}],{i,3},{j,3},{k,3}];
 harm[n_,m_]:=Exp[I m ph] ss^(m/2) D[LegendreP[n,y],{y,m}]/(2^(-n)Binomial[2n,n] n!/(n-m)!);
 metric[k_,n_,m_,h_,p_,q_]:=With[{z=harm[n,m]},With[{hy=x (p D[z,y]+I q D[z,ph]/ss),hp=x (p D[z,ph]-I q ss D[z,y])},
    x^k {{h z,hy,hp},{hy,0,0},{hp,0,0}}]];
 dr[h_]:=Module[{dg},dg=Table[Cancel[Sum[gi[[i,l]]((D[h[[l,k]],coord[[j]]]+D[h[[l,j]],coord[[k]]]-D[h[[j,k]],coord[[l]]])/2-
        Sum[h[[l,s]]conn[[s,j,k]],{s,3}]),{l,3}]],{i,3},{j,3},{k,3}];
   Table[Cancel[Sum[D[dg[[i,j,k]],coord[[i]]]-D[dg[[i,j,i]],coord[[k]]]+
       Sum[dg[[i,i,l]]conn[[l,j,k]]+conn[[i,i,l]]dg[[l,j,k]]-dg[[i,l,k]]conn[[l,j,i]]-conn[[i,l,k]]dg[[l,j,i]],{l,3}],{i,3}]],{j,3},{k,3}]];
 source[f_,t_]:=2 Table[D[f,coord[[i]]]D[t,coord[[j]]]+D[t,coord[[i]]]D[f,coord[[j]]],{i,3},{j,3}];
 err[h_,f_,t_]:=Map[Cancel,dr[h]-source[f,t],{2}];
 dm[h_,f_]:=Module[{mat=Tr[gi.h]gi/2-gi.h.gi},Cancel[Sum[D[x^2 mat[[i,j]]D[f,coord[[j]]],coord[[i]]],{i,3},{j,3}]/x^2]];
 ff=x^2 harm[2,1]; gg=x^3 harm[3,1]; bb=1/x;
 hf=metric[1,2,1,-8,-2,0]; hg=metric[2,3,1,-6,-1,0];
 ansatz=Sum[metric[5,n,2,alpha[n],bet[n],0],{n,{3,5}}]+Sum[metric[5,n,2,0,0,ax[n]],{n,{2,4}}];
 vars={alpha[3],bet[3],alpha[5],bet[5],ax[2],ax[4]};
 poly=Flatten[CoefficientList[Numerator[Cancel[# Exp[-2 I ph]]],y]&/@Flatten[err[ansatz,ff,gg]]];
 sol=First[Solve[Thread[poly==0],vars]];
 hfg=ansatz/.sol;
 checks=And@@(TrueQ[FullSimplify[#==0, x>0 && -1<y<1 && Element[ph,Reals]]]&/@Flatten[{err[hf,bb,ff],err[hg,bb,gg],err[hfg,ff,gg]}]);
 ell3[v_]:=Integrate[Cancel[harm[3,2]Exp[-4 I ph]v],{y,-1,1}]/Integrate[Cancel[harm[3,2]^2 Exp[-4 I ph]],{y,-1,1}];
 residual=ell3/@({dm[hfg,bb],dm[hf,gg],dm[hg,ff]}/x^2);
 pair=Cancel[-Total[residual]/(4*5-3*4)-2 ell3[bb ff gg/x^4]];
 hh=harm[3,2]; rot=FullSimplify[(harm[1,1]D[hh,y]+I D[harm[1,1],y]D[hh,ph])/harm[3,3], -1<y<1 && Element[ph,Reals]];
 <|"all Ricci residuals zero"->checks,"H3 Pe3 H5 Pe5 Pax2 Pax4"->(vars/.sol),"three Laplacian cross terms"->residual,
   "xi at b x^4 Y32"->pair,"R+ Y32 / Y33"->rot,"test"->TrueQ[checks && pair==-43/15 && rot==1]|>]
