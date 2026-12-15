(* Exact finite checks; Get[".../checks.wl"] returns an Association of True entries.
   Formal STF tensors and frequencies. The physical real source includes complex
   conjugate partners. No complex conjugation in the mode pairings. *)
Module[{x,p,q,z,n,eplus,eminus,t1,tm1,t2,tm2,t0,stf,prod,
        d1,d2,d3,lam,alpha,af,ar,w2,
        basis,ev,pv,ee,qq,gen,dgen,xgen,mom,project,
        fwd,rev,skew,newskew,jac,rot,
        shift,comm,pot,u,v,stat},
  n={0,0,1};eplus={1,I,0};eminus={1,-I,0};
  t0=DiagonalMatrix[{-1,-1,2}];
  t1=Outer[Times,n,eplus]+Outer[Times,eplus,n];
  tm1=Conjugate[t1];t2=Outer[Times,eplus,eplus];tm2=Conjugate[t2];
  stf[z_]:=(z+Transpose[z])/2-Tr[z] IdentityMatrix[3]/3;
  prod[a_,b_]:=stf[a.b+b.a];
  project[z_,v_]:=Tr[z.Conjugate[v]]/Tr[v.Conjugate[v]];
  d1=p-x/4;d2=q-x/4;d3=-p-q+x/2;
  lam=32/45;
  af=263 x/105+40(p+q)/7;
  ar=-526 x/105-160 q/7;
  w2=-4096 d1 (d2-d3)/27;
  (* Symplectic vector field in five real canonical STF directions. *)
  basis={t0/Sqrt[6],DiagonalMatrix[{1,-1,0}]/Sqrt[2],Re[t1]/Sqrt[2],
         Im[t1]/Sqrt[2],Im[t2]/Sqrt[2]};
  ev=Array[Unique["u"]&,5];pv=Array[Unique["v"]&,5];
  ee=ev.basis;qq=2 pv.basis;
  gen=alpha Tr[ee.qq.qq]/2;
  xgen=Table[D[gen,pv[[j]]],{j,5}].basis;
  dgen=-2 Table[D[gen,ev[[j]]],{j,5}].basis;
  comm[a_,b_]:=a.b-b.a;
  mom=Expand[comm[xgen,qq]+comm[ee,dgen]];
  (* Both the source change acting on the lower kinetic term and the induced
     response change are included. Divide by two for Q/(2 g_A g_B). *)
  shift[a_,b_,da_,db_]:=Expand[(-alpha prod[I lam da a,I lam db b]
                        -I lam (da+db) alpha (prod[a,I lam db b]+prod[b,I lam da a]))/2];
  fwd=project[shift[t1,t1,d1,d2],t2];
  rev=project[shift[t1,tm2,d1,d3],tm1];
  skew=w2/8;newskew=skew+4(fwd-rev);
  jac=Expand[(2 I alpha lam (-d3)) (4 I lam (-d3))
            +(2 I alpha lam (-d2)) (4 I lam d2)];
  (* A rigid probe rotation uses the same STF orientation. *)
  rot[v_,a_]:=comm[{{0,-v[[3]],v[[2]]},{v[[3]],0,-v[[1]]},
                      {-v[[2]],v[[1]],0}},a];
  pot=3 (u t0+v t2).(u t0+v t2)-(n.(u t0+v t2).n)(u t0+v t2)-Outer[Times,n,n] Tr[(u t0+v t2).(u t0+v t2)]/2;
  stat=D[project[pot,t2],u,v];
  <|"static primitive"->(stat==-8),
    "source-decay pairing"->(-5*3*(2/15)/4==-1/2),
    "STF norms"->({Tr[t1.tm1],Tr[t2.tm2]}=={4,4}),
    "angular means"->(Integrate[{z^2(1-z^2),(1-z^2)^2}/2,{z,-1,1}]=={2/15,8/15}),
    "Rz convention"->(rot[n,t1]==-I t1 && rot[n,t2]==-2 I t2),
    "mixed products"->(prod[t1,t1]==2 t2 && prod[t1,tm2]==2 tm1),
    "canonical source"->(Expand[xgen-alpha prod[ee,qq]]==ConstantArray[0,{3,3}]),
    "canonical moment"->(Expand[dgen+alpha stf[qq.qq]]==ConstantArray[0,{3,3}]),
    "rotation moment"->(mom==ConstantArray[0,{3,3}]),
    "tilt at synchronism"->(-192/5+(88*4/15+10*4^2/3)/2==0),
    "incident amplitude identity"->(Expand[4 af+ar-526 x/105-160 p/7]==0),
    "synchronous flux subtraction"->(Expand[(512/45)(-4 af d3+ar d2)/.{x->4,p->1}]
                        ==Expand[(2306048/4725)(q-1)]),
    "raw chart a1-a2"->(Together[skew-8(-64/27)d1(d2-d3)]==0),
    "shear"->(Expand[8 newskew-w2-64 alpha lam^2 d1(d2-d3)]==0),
    "pullback"->(Expand[newskew+jac-skew]==0),
    "reported zero"->(Expand[newskew/.alpha->75/16]==0)|>
]


