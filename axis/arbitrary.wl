(* General first-order Kerr horizon. Same +---, u=I a, psi=I phi as general/PROOF.md.
   R>0, |a|<R, -1<y<1. Angular data are not specialized to any degree.
   The slots J,G are functions of y with J'=-lambda H and G'=(2-lambda)J.
   U=Delta^2 ug(r), P=Delta pm(r); ug,pm regular at the horizon.
   Output is a list of exact checks for the two helicities in order. *)
Module[{r,y,u,R,b,d,s,t,ar,ah,sg,sh,dd,om,f,gi,g,x0,x1,kx,grad,deriv,ex,
        calc,l,j,hh,gg,ug,pm,uu,pp,n,cw,cg,jj,fr,rp,me,pr,ang},
 b=(R^2-u^2)/(2R);d=R-b;s=1-y^2;t=Sqrt[s];ar=r^2-u^2;ah=R^2-u^2;
 sg=r^2-u^2 y^2;sh=R^2-u^2 y^2;dd=r^2-2 b r-u^2;om=u/ah;
 f=2b r/sg;
 g={{1-f,-1,0,-u s f},{-1,0,0,-u s},{0,0,-sg/s,0},{-u s f,-u s,0,s(ar-u^2 s f)}};
 gi={{u^2 s,-ar,0,-u},{-ar,-dd,0,-u},{0,0,-s,0},{-u,-u,0,1/s}}/sg;
 x0={ar,dd/2,0,u}/sg;x1={0,-1,0,0};kx={1,0,0,om};
 n={1,0,0,u s};
 uu=dd^2 ug[r];pp=dd pm[r];
 cw=8d^2 ug[R];cg=2 d pm[R];
 deriv[a_,i_]:=Switch[i,2,D[a,r],3,D[a,y],_,0];
 ex[v_]:=Table[deriv[v[[k]],i]-deriv[v[[i]],k],{i,4},{k,4}];
 ang={j'[y]->-l hh[y],gg'[y]->(2-l)j[y]};
 calc[ep_]:=Module[{z,w,be,e2,ed,h0,h1,h2,nn,nb,bb,dy,dh,dhh,met,inv,dh1,
       back,first,full,prim,prm,avec,ff,flux,arr,vals,area,mag,kk,geometry,cross},
   z=r-ep u y;w=r+ep u y;
   be={-ep u,0,sg/s,ep ar};
   e2={-ep u t,0,-t,ep/t}/z;ed={ep u t,0,-t,-ep/t}/w;
   h0=gg[y]/s;h1=(l-2)j[y]/t;h2=l(l-2)hh[y];
   nn=uu(h2-2 ep u t h1/z);
   nb=t ((D[uu,r]-uu/z-uu/w)h1-ep u t(1/z-1/w) h0 D[uu,r]);
   bb=s (D[uu,{r,2}]-2D[uu,r]/z) h0;
   dy[v_,q_]:=Outer[Times,v,q];
   dh=(nn dy[n,n]+nb(dy[n,be]+dy[be,n])+bb dy[be,be])/w^2;
   geometry={Together[x0.g.x1-1],Together[e2.g.ed+2],Together[n.x0-1],Together[n.ed],Together[be.x0],
       Together[be.ed+2z/t],Together[x0.dh.x0-nn/w^2],Together[x0.dh.ed+2z nb/(t w^2)],
       Together[ed.dh.ed-4z^2 bb/(s w^2)],Together[Tr[gi.dh]]};
   dhh=Map[Together,dh/.r->R,{2}];met=g/.r->R;inv=gi/.r->R;
   area=Together[-s/sh dhh[[3,3]]+sh/(ah^2 s)dhh[[4,4]]];
   dh1=-inv.dhh.inv;
   back=ex[g[[All,4]]]/.r->R;
   first=ex[dh[[All,4]]]/.r->R;
   full=sh (inv.first.inv+dh1.back.inv+inv.back.dh1+Tr[inv.dhh]inv.back.inv/2)[[1,2]];
   prim=-ep ah^2 cw gg[y]/(R+ep u y)^2;
   kk=Together[(full-D[prim,y])/.ang];
   cross=Together[full-ah^2/sh (D[kx.dh[[All,4]],r]/.r->R)];
   avec=ConstantArray[0,4];
   avec[[1]]=-(l hh[y] pp+ep u j[y] D[pp,r])/z;
   avec[[3]]=-j[y](w D[pp,r]-pp)/s;
   avec[[4]]=u s avec[[1]]-ep s avec[[3]];
   ff=ex[avec]/.r->R;
   flux=sh (inv.ff.inv)[[1,2]];
   prm=ah cg j[y]/(R-ep u y);
   mag=Together[(avec[[4]]/.r->R)-ep prm];
   arr={geometry,Map[Together,kx.dhh],Together[D[kx.dh.kx,r]/.r->R],area,kk,cross,
         Together[kx.avec/.r->R],Together[(flux-D[prm,y])/.ang],mag,
         Together[ar avec[[1]]+u avec[[4]]+(l w hh[y]+ep u j[y])pp]};
   Flatten[arr]
 ];
 {Map[Together,gi.g-IdentityMatrix[4],{2}],Together[Det[g]-sg^2],
  Together[(D[uu,{r,2}]/.r->R)-cw],Together[(D[pp,r]/.r->R)-cg],calc[1],calc[-1]}
]


