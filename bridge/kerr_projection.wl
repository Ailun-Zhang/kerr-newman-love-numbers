(* Kerr background b=1, all algebra on a non-null chart.
   r=x+1, y=cos(theta), w=i phi, u=i a, Delta and A nonzero, |y|<1.
   Signature -+++. N=+ is psi0, N=- the scaled psi4. *)
Module[{xx,yy,ww,uu,rr,h0,ih,ss,dd,ea,sg,xxb,xxa,coef,coord,conn,reduce,
    dg,hess,grad,vv,nn,kinL,kinN,kinM,kinB,kt,theta,kpair,metric,check,tests,
    leg,sp1,lap,angular,out,m0,lam,as0,h1,p0,p1,p2,content,dy,dx,k0,rval,shift,
    e1,e2,w1,Z0,b0,norm,t0,eta},
 rr=xx+1;ss=1-yy^2;dd=xx^2-1-uu^2;ea=dd+uu^2 ss;sg=rr^2-uu^2 yy^2;
 xxb=xx-uu yy;xxa=xx+uu yy;coord={xx,yy,ww};reduce[q_]:=Factor[Cancel[Together[q]]];
 h0=DiagonalMatrix[{ea/dd,ea/ss,-dd ss}];ih=Inverse[h0];
 conn=Table[Sum[ih[[k,l]](D[h0[[i,l]],coord[[j]]]+D[h0[[j,l]],coord[[i]]]-D[h0[[i,j]],coord[[l]]])/2,{l,3}],{k,3},{i,3},{j,3}];
 grad={1,-uu,0};vv=ih.grad;
 hess=Table[-grad.conn[[All,i,j]],{i,3},{j,3}];
 dg[x_,z_]:=Table[Sum[x[[i]]D[z[[k]],coord[[i]]],{i,3}]+x.conn[[k]].z,{k,3}];
 kinL={(rr^2-uu^2)/dd,1,0,uu/dd};
 kinN={rr^2-uu^2,-dd,0,uu}/(2sg);
 kinM={uu Sqrt[ss],0,-Sqrt[ss],-1/Sqrt[ss]}/(Sqrt[2](rr+uu yy));
 kinB={-uu Sqrt[ss],0,-Sqrt[ss],1/Sqrt[ss]}/(Sqrt[2](rr-uu yy));
 kt={-ea/sg,0,0,2rr uu ss/sg};theta=-kt sg/ea;
 kpair[p_,q_]:=Rest[(theta.p)q-(theta.q)p];
 tests=Map[reduce,hess-xxa(h0-Outer[Times,grad,grad])/ea,{2}];
 check[n_]:=Module[{v},
   v={uu,1,n ea/(dd ss)};
   reduce/@Flatten[{v.h0.v,grad.v,vv.h0.vv-1,dg[v,vv]-xxa v/ea,
      dg[v,v]-2uu xxb v/ea,dg[vv,v]-xxb(dd-uu^2 ss)v/ea^2,
      If[n==1,kpair[kinL,kinM]+Sqrt[ss](1+xxb)v/(Sqrt[2]ea),
        kpair[kinB,kinN]-Sqrt[ss]dd v/(2Sqrt[2](1+xxb)ea)]}]
 ];
 (* Exact transformation of d Phi conjugate to the two scalar Maxwell branches. *)
 k0=ss h1-m0 as0;p2=(lam p0-2uu m0 p1)/dd;
 content=(as0 p0+uu k0 p1/lam)/xxb;
 dy[z_]:=D[z,yy]+h1 D[z,as0]+(2yy h1-(lam-m0^2/ss)as0)D[z,h1]/ss;
 dx[z_]:=D[z,xx]+p1 D[z,p0]+p2 D[z,p1]+uu m0 z/dd;
 rval[n_]:=-ss xxb(uu dx[content]+dy[content]+n ea m0 content/(dd ss))/ea;
 out=reduce/@{rval[1]+(ss h1+m0 as0)p0/dd,rval[-1]+k0 p2/lam};
 {tests,check[1],check[-1],out}
]
