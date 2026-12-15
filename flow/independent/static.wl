(* Run in a fresh Wolfram Language kernel, no input files required. *)
Begin["IndependentChecks`"];
(* 1 — Generic resultant and neutral charge *)
ClearAll[q,z,w,t,y,u,ff,ll,pol,zc,qc];
ff=(5880+203910 z+(160875 q^2-156240)z^2)w^2+q z(2600-66170 z)w+1920+13892 z-62927 z^2;
ll=q z(5265 z-1300)w^3+(960+33856 z+(32175 q^2-24216)z^2)w^2+2080 q z^2 w+288+100 z-4553 z^2;
pol=Expand[Cancel[Resultant[ff,ll,w]/(3 z-4)]/.q->Sqrt[t]];
qc=5760+731760 z+15953872 z^2-58570729 z^3+31249212 z^4;
zc=z/.First@Solve[qc==0 && 0<z<1,z,Reals];
Print[{FreeQ[pol,q],PolynomialQ[pol,{t,z}],Exponent[pol,z],Exponent[pol,t],Factor[(pol/.t->0)/qc^2],CountRoots[qc,{z,0,1}],CountRoots[qc,{z,384/1000,385/1000}],N[{Sqrt[zc],Sqrt[-(ff/.w->0)/Coefficient[ff,w,2]/.{q->0,z->zc}]},16],Factor[Resultant[ff/.w->0,ll/.w->0,z]],Factor[pol/.z->0],Factor[pol/.z->1],Factor[ff/.{w->1,z->1}]}];

(* 2 — Descartes coefficients and pure electric resultant *)
change=Cancel[(1+y)^9(1+u)^3(pol/.{z->y/(1+y),t->u/(1+u)})];
arr=CoefficientList[change,{y,u}];
checkleft=Table[Min[CoefficientList[Cancel[(1+y)^9(Coefficient[pol,t,k]/.z->(384+385 y)/(1000(1+y)))],y]]>0,{k,1,3}];
e0=Expand[ff/.w->-q/.q->Sqrt[t]];
e1=Expand[ll/.w->-q/.q->Sqrt[t]];
relec=Factor[Resultant[e0,e1,z]];
back=Cancel[-Coefficient[Expand[(Coefficient[e1,z,2]e0-Coefficient[e0,z,2]e1)],z,0]/Coefficient[Expand[(Coefficient[e1,z,2]e0-Coefficient[e0,z,2]e1)],z,1]];
jac=Det[D[{e0,e1},{{t,z}}]];
Print[{Sign[arr],Sign[Total/@arr[[8;;9]]],checkleft, Factor[pol/.z->1/.t->1],CountRoots[pol/.z->1,{t,0,1}],relec,back,CountRoots[relec,{t,0,1}],PolynomialGCD[relec,Numerator[Together[jac/.z->back]]],PolynomialGCD[relec,Denominator[back]], N[Table[{Sqrt[v],v,back/.t->v},{v,t/.Solve[relec==0&&0<t<1,t,Reals]}],14]}];

(* 3 — Degeneracy tests *)
disc=FactorList[Discriminant[pol,z]];
disc2=Table[{Exponent[f[[1]],t],f[[2]],If[Exponent[f[[1]],t]>0,CountRoots[f[[1]],{t,0,1}],-1],If[Exponent[f[[1]],t]<3&&Exponent[f[[1]],t]>0,f[[1]],""]},{f,disc}];
fp=Factor[ff/.w->0];
fpz=z/.First@Solve[fp==0&&0<z<1,z,Reals];
bpz=z/.First@Solve[(ll/.w->0)==0&&0<z<1,z,Reals];
p0z=Coefficient[ll,w,3];
Print[{disc2,Factor[pol/.z->1300/5265],CountRoots[pol/.z->1300/5265,{t,0,1}],N[{bpz,fpz},16],CountRoots[pol/.t->1,{z,0,1}], N[{Sqrt[50+2 Sqrt[328441]]/Sqrt[4553],Sqrt[bpz]},16],Factor[PolynomialGCD[ff/.{q->0,z->0},ll/.{q->0,z->0}]], Factor[Coefficient[pol,z,9]],CountRoots[Coefficient[pol,z,9],{t,0,1}]}];

(* 4 — Independent physical domain discriminant test *)
deg13=First[Select[disc,Exponent[First[#],t]==13&]][[1]];
tb=t/.First[Solve[deg13==0&&0<t<1,t,Reals]];
subres[a_,b_,v_]:=Last[FixedPointList[Function[pair,If[Exponent[pair[[2]],v]==1,pair,{pair[[2]],Last[FactorTermsList[Numerator[Together[PolynomialRemainder[pair[[1]],pair[[2]],v]]],v]]}]],{a,b},15]][[2]];
sb=subres[pol,D[pol,z],z];
zb=Cancel[-Coefficient[sb,z,0]/Coefficient[sb,z,1]];
Print[{N[{tb,Sqrt[tb],zb/.t->tb},18],Exponent[PolynomialGCD[Coefficient[sb,z,1],deg13],t],PolynomialRemainder[Numerator[Together[pol/.z->zb]],deg13,t],PolynomialRemainder[Numerator[Together[D[pol,z]/.z->zb]],deg13,t], CountRoots[pol/.t->1/2,{z,0,1}],CountRoots[pol/.t->1/1000,{z,0,1}]}];

(* 5 — Normalization and reversal thresholds *)
hh[n_,j_]:=(-1)^j 4^n (n+j)!(n-j)!(n!)^2/((2n+1)!(2n)!);
ag=70728+205786 t+67515 t^2;bg=5852968+523864 t-659120 t^2;
ae=8554+11683 t;be=453024-116688 t;
af6=-53888/8423415-8513408 u^2/16081065;af7=-370912 u/176715;
agk=af6-2u af7/7;
af3=32(288-100u^2-4553u^4)/3378375;
aek=af3-u/4(4096u/219375-128512u^3/804375)-8u^2/135(-3312u^2/17875)+4u^3/121(176u/14625);
tp=t/.First@Solve[relec==0&&43/1000<t<44/1000,t,Reals];zp=back/.t->tp;
Print[{hh[3,1],hh[3,2],hh[6,2],(32*5*288/16891875)hh[3,1],(32*5880/16891875)hh[3,2],Factor[Coefficient[ff,w,2]/5880/.q->0],Expand[agk/(agk/.u->0)],Expand[aek],N[aek/.u->I Sqrt[bpz],16],Factor[bg ae-ag be],{ag/bg,ae/be}/.t->1,N[Sqrt[(1-t){ag/bg,ae/be}]/.t->9/25,14],N[{Sqrt[tp],Sqrt[zp],Sqrt[(1-tp)zp],jac/.{t->tp,z->zp}},24],N[{Sqrt[8841/731621],Sqrt[115/1142],Sqrt[t/.First@Solve[672 t^2+430 t-75==0&&t>0,t,Reals]]},14],Integrate[(1-y^2)^3(y^2-1/5)^3,{y,-1,1}]/2}];

(* 6 — Hertz reconstruction with raw harmonic projection *)
ClearAll[monic,her,project,raw,ch,r,y,u,flat];
monic[l_,m_]:=Expand[D[LegendreP[l,y],{y,m}]/(2^-l Binomial[2 l,l] l!/(l-m)!)];
her[l_,m_,j_]:=her[l,m,j]=Module[{v,pol1,lin},pol1=r^(l+j)+Sum[v[k]r^k,{k,0,l+j-1}];lin=Expand[(r^2-u^2)D[pol1,r,r]+(2(1-j)r+2m u)D[pol1,r]-(l(l+1)-j(j-1))pol1];Expand[pol1/.First[Solve[Thread[CoefficientList[lin,r]==0],Array[v,l+j,0]]]]];
ch[l_,m_,j_,eps_]:=ch[l,m,j,eps]=Module[{zz=r-eps u y,ww=r+eps u y,la=l(l+1),h=monic[l,m],J,a,g,rad=her[l,m,j],cn,cb,nb},
J=(1-y^2)D[h,y]-m y h;a=J+eps m h;g=2(y+eps m)a-la(1-y^2)h;
cn=rad(la(la-2)h-2eps u(la-2)a/zz);cb=(D[rad,r,r]-2D[rad,r]/zz)g;nb=(la-2)a(D[rad,r]-rad/zz-rad/ww)-eps u g D[rad,r](1/zz-1/ww);
Cancel[If[j==2,(cn-2eps u nb+u^2 cb)/((l+2)!/(l-2)!ww^2),(la h rad+eps u(J-eps m h)D[rad,r])/(la zz)]]];
avg[f_]:=With[{v=CoefficientList[Expand[f],y]},Sum[If[OddQ[k],v[[k]]/k,0],{k,1,Length[v]}]];
project[f_,l_,m_]:=Cancel[avg[f monic[l,m](1-y^2)^m]/avg[monic[l,m]^2(1-y^2)^m]];
raw[l_,k_,m_,j_]:=If[k>l,0,project[Normal[Series[((1-u/r)/(1+u/r))^(m/2)(ch[l,m,j,1]+(-1)^(l-k)ch[l,m,j,-1])/2,{r,Infinity,-k}]]//Function[val,Coefficient[Expand[val],r,k]],k,m](-1)^((l-k)j)];
table[m_,top_,j_]:=Table[raw[l,k,m,j],{k,m,top},{l,m,top}];
Print[{her[3,1,1],table[3,6,2],table[3,6,1],First[Inverse[table[3,6,2]]],First[Inverse[table[3,6,1]]],First[Inverse[table[6,8,2]]],First[Inverse[table[6,8,1]]]}];

(* 7 — Cartesian conversion *)
ClearAll[solidraw,solidmat,angular];
solidraw[l_,k_,m_]:=If[k>l,0,Module[{f},f=Expand[(1-u^2/r^2)^(m/2) r^m Sum[Coefficient[monic[l,m],y,p](r y)^p(r^2-u^2(1-y^2))^((l-m-p)/2),{p,Mod[l-m,2],l-m,2}]];project[Coefficient[Expand[Normal[Series[f,{r,Infinity,-k}]]],r,k],k,m]]];
solidmat[m_,top_]:=Table[solidraw[l,k,m],{k,m,top},{l,m,top}];
solidtochannel[m_,top_,j_]:=Simplify[Inverse[table[m,top,j]].solidmat[m,top]];
Print[{solidmat[6,8],First[solidtochannel[6,8,2]],First[solidtochannel[6,8,1]],First[Inverse[solidtochannel[6,8,2]]],First[Inverse[solidtochannel[3,6,1]]],Last[Transpose[solidtochannel[2,6,2]]],solidtochannel[1,3,1]}];

(* 8 — Descent to dipoles and finite charge samples *)
gr=Simplify[Inverse[solidmat[1,3]].Table[raw[l,k,1,2],{k,1,3},{l,2,3}]];
ma=Simplify[Inverse[solidtochannel[1,3,1]]];
cases=Table[Module[{zr,wr}, zr=Sort[z/.NSolve[(pol/.t->qq^2)==0&&0<z<1,z,Reals,WorkingPrecision->60]];
wr=Table[First@MinimalBy[w/.NSolve[(ff/.{z->zz,q->qq})==0,w,Reals,WorkingPrecision->50],Abs[ll/.{z->zz,q->qq,w->#}]&],{zz,zr}];
{qq, Sqrt[zr],wr,(wr+qq)/(1+qq wr),Max[Abs[Table[ll/.{q->qq,z->zr[[k]],w->wr[[k]]},{k,2}]]]}],{qq,{1/100000,1/5,1/2,4/5,99/100,999999/1000000,1}}];
Print[{gr,Simplify[gr.{16u/15,1}],ma,Simplify[ma.{8u^2/25,+8u/15,1}],N[cases,12],Factor[ff/.{w->-1,q->1}],Factor[ff/.{w->1,q->1}],Factor[ff/.{w->1,q->-1}]}];

(* 9 — Static Schwarzschild polar gauge and quadratic fields *)
ClearAll[rd,x,xx,ex,ap,av,bb,gg,ee,pa,pv,bp,mp,mo,lp,lv,ci,di,ko,ord,qn,sp,sv,aa,ub,bp2,b2,p2,v2,lv2,sp2,sv2,power,ell,source,coeff,sol2,compute2];
rd=x^2-1;ex=(x+1)/(x-1);ap=gg x rd;av=ee (x-1)(x^2-1/5);bb=gg(x^2-1/5);pa=D[ap,x];pv=D[av,x];bp=D[bb,x];mp=ap^2-ex av^2;mo=pa ap-ex pv av;
ci[l_]:=project[monic[3,1]^2,l,2];di[l_]:=project[monic[3,1]monic[l,2],3,3];ko[l_]:=12-l(l+1)/2;
lp[f_,l_]:=rd D[f,x,x]+2x D[f,x]-(l(l+1)+4/rd)f;
lv[f_,l_]:=rd D[f,x,x]+2(x-1)D[f,x]-l(l+1)f;
aa[l_]:=Cancel[-24 ci[l]mp/(l(l+1)-2)];
sp2[l_]:=Cancel[D[aa[l],x]-2x aa[l]/rd+ci[l](2mo+2rd bp pa+24bb ap+ex(rd pv^2+ko[l]av^2))];
sv2[l_]:=Cancel[ci[l](2rd(bp+pa)pv+24bb av+2ko[l]ap av)];
sol2[op_,src_,l_]:=Module[{rr=0,co,vv,res},Do[res=Cancel[op[rr,l]+src];co=Expand[SeriesCoefficient[res,{x,Infinity,-k}]];If[k==l, If[co=!=0,Print["resonance",l,co]],rr=rr-co x^k/(k(k+1)-l(l+1))],{k,6,0,-1}];Expand[rr]];
p2[l_]:=p2[l]=sol2[lp,sp2[l],l];v2[l_]:=v2[l]=sol2[lv,sv2[l],l];
bp2[l_]:=bp2[l]=Cancel[x aa[l]/rd+2 p2[l]/rd-ci[l]mo];
b2[l_]:=b2[l]=Cancel[(rd D[bp2[l],x]+4x bp2[l]-(2+l(l+1)/2)aa[l]-x D[aa[l],x]+ci[l](2bb^2+2bb(rd D[bb,x,x]+4x bp)+2rd bp^2+mp ko[l]))/(l(l+1)-2)];
Print[Table[{l,ci[l],di[l],p2[l],v2[l],Series[Cancel[D[b2[l],x]-bp2[l]],{x,Infinity,1}]},{l,{2,4,6}}]];

(* 10 — Cubic static octupoles *)
ClearAll[ab,ba,tensor,a3,r3,sp3,sv3,res3,part,ng,ne];
ab[l_]:=1-l(l+1)/24;ba[l_]:=1-ab[l];tensor[l_]:=2(l(l+1)ab[l]+12ba[l])/10;
a3[l_]:=a3[l]=Cancel[tensor[l](bb aa[l]-2(ap p2[l]-ex av v2[l])+ex ap av^2 ci[l])];
r3[l_]:=r3[l]=Cancel[ba[l] bp aa[l]-2(ba[l](pa p2[l]-ex pv v2[l])+ab[l](D[p2[l],x]ap-ex D[v2[l],x]av))+4ex ap pv av ci[l]/3];
sp3[l_]:=Cancel[D[a3[l],x]-2x a3[l]/rd-2 r3[l]+rd(2bp2[l]-D[aa[l],x])pa+2rd bp D[p2[l],x]+2bb l(l+1)p2[l]-24ap(aa[l]-b2[l]+bb^2 ci[l])+l(l+1)aa[l]ap/2+ex(2rd pv D[v2[l],x]+2ap rd pv^2 ci[l]+l(l+1)av v2[l]+2(ap-bb)ko[l]av^2 ci[l])];
sv3[l_]:=Cancel[rd(2bp2[l]-D[aa[l],x]+2D[p2[l],x])pv+2rd(bp+pa)D[v2[l],x]+2bb l(l+1)v2[l]-24av(aa[l]-b2[l]+bb^2 ci[l])+l(l+1)(aa[l]av+2p2[l]av+2ap v2[l])/2-4bb ko[l]ap av ci[l]];
res3[op_,src_]:=Module[{rr=0,co,res},Do[res=Cancel[op[rr,3]+src];co=Expand[SeriesCoefficient[res,{x,Infinity,-k}]];If[k==3,Return[-co/7,Module],rr=rr-co x^k/(k(k+1)-12)],{k,9,3,-1}];-co/7];
ng=res3[lp,Total[Table[di[l]sp3[l],{l,{2,4,6}}]]];ne=res3[lv,Total[Table[di[l]sv3[l],{l,{2,4,6}}]]];
Print[{ng,ne,Expand[16891875/32 {ng,ne/5}],Expand[16891875/32 {ng,ne/5}-{5880gg^3+1920gg ee^2,960gg^2 ee+288ee^3}]}];

(* 11 — Adding an independent electric dipole *)
ClearAll[de,vd,pd,cx,dx,llm,ac,bc,tc,kk,sdd,add,mo2dd,pdd,bpdd,bdd,spdd,mix,vmix,rggd,rgdd,aa3dd,r3dd];
vd=de(x-1);pd=de;
cx[l_]:=project[monic[3,1],l,2];dx[l_]:=project[monic[l,2],3,3];llm[l_]:=l(l+1);
ac[l_]:=(14-llm[l])/24;bc[l_]:=1-ac[l];tc[l_]:=2(llm[l]ac[l]+2bc[l])/10;kk[l_]:=(llm[l]-10)/2;
add=Cancel[ex vd^2];mo2dd=Cancel[-ex pd vd];
sdd=Cancel[D[add,x]-2x add/rd+2mo2dd+ex(rd pd^2-vd^2)];pdd=sol2[lp,sdd,2];
bpdd=Cancel[x add/rd+2pdd/rd-mo2dd];bdd=Cancel[(rd D[bpdd,x]+4x bpdd-5add-x D[add,x]+ex vd^2)/4];
mix[l_]:=cx[l](2rd(bp+pa)pd+4bb vd+(14-llm[l])ap vd);
vmix[l_]:=vmix[l]=sol2[lv,mix[l],l];
rggd=Total[Table[dx[l](rd(2bp2[l]-D[aa[l],x]+2D[p2[l],x])pd-4vd(aa[l]-b2[l]+bb^2 ci[l])+kk[l](aa[l]+2p2[l])vd),{l,{2,4,6}}]]/.ee->0;
rggd+=Total[Table[di[l](2rd(bp+pa)D[vmix[l],x]+2bb llm[l]vmix[l]+llm[l]ap vmix[l]-2bb(14-llm[l])ap vd cx[l]),{l,{2,4}}]];
aa3dd=di[2]tensor[2](bb add-2 ap pdd-ex ap vd^2)+Total[Table[2dx[l]tc[l]ex(vd vmix[l]+ap vd^2 cx[l]),{l,{2,4}}]];
r3dd=di[2](ba[2]bp add-2ba[2]pa pdd-2ab[2]D[pdd,x]ap+2ex ap pd vd ba[2])+Total[Table[2dx[l]ex(bc[l]pd vmix[l]+ac[l]D[vmix[l],x]vd),{l,{2,4}}]];
rgdd=D[aa3dd,x]-2x aa3dd/rd-2r3dd+di[2](rd(2bpdd-D[add,x])pa+2rd bp D[pdd,x]+12bb pdd-24ap(add-bdd)+3add ap+ex(2ap rd pd^2-2(ap-bb)vd^2))+Total[Table[dx[l]ex(2rd pd D[vmix[l],x]+2kk[l]vd vmix[l]),{l,{2,4}}]];
Print[{pdd,bdd,Table[{cx[l],dx[l],di[l]},{l,{2,4,6}}],res3[lp,rgdd],res3[lv,rggd],Expand[16891875/32 {(16/25)res3[lp,rgdd],(-4/25)res3[lv,rggd]}]}];

(* 12 — Mixed axial metric shift in the Maxwell equation *)
ClearAll[ya,xb,t2,amx,rmx,smx,pmx,bpmx,bmx,forceV,axsh,axd,axv,sourcevdd,sourcevvd,vgd,vvg];
ya[l_]:=(llm[l]+10)/(2llm[l]);xb[l_]:=1-ya[l];t2[l_]:=2(2ya[l]+12xb[l])/(llm[l]-2);
amx[l_]:=Cancel[2ex av vd t2[l]cx[l]];rmx[l_]:=Cancel[2ex(pv vd xb[l]+pd av ya[l])cx[l]];
smx[l_]:=Cancel[D[amx[l],x]-2x amx[l]/rd-2rmx[l]+ex(2rd pv pd+(14-llm[l])av vd)cx[l]];
pmx[l_]:=pmx[l]=sol2[lp,smx[l],l];bpmx[l_]:=bpmx[l]=Cancel[x amx[l]/rd+2pmx[l]/rd+rmx[l]];
bmx[l_]:=bmx[l]=Cancel[(rd D[bpmx[l],x]+4x bpmx[l]-(2+llm[l]/2)amx[l]-x D[amx[l],x]-ex av vd(14-llm[l])cx[l])/(llm[l]-2)];
forceV[p_,a_,b_,db_,v_,le_,lm_]:=rd(2db-D[a,x]+2D[p,x])D[v,x]-2le v(a-b)+(le+lm-12)(a+2p)v/2;
axsh=Cancel[-4rd ex(pv vd-pd av)/10];axd=-di[2]-Total[Table[xb[l]cx[l]kk[l]dx[l],{l,{2,4}}]];axv=Total[Table[((14-llm[l])/2-xb[l]llm[l]/2)cx[l]di[l],{l,{2,4}}]];
sourcevdd=di[2]forceV[pdd,add,bdd,bpdd,av,12,6]+Total[Table[dx[l]forceV[pmx[l],amx[l],bmx[l],bpmx[l],vd,2,llm[l]],{l,{2,4}}]]-axd(D[axsh,x]vd+2axsh pd);
sourcevvd=(Total[Table[dx[l]forceV[p2[l],aa[l],b2[l],bp2[l],vd,2,llm[l]],{l,{2,4,6}}]]/.gg->0)+Total[Table[di[l]forceV[pmx[l],amx[l],bmx[l],bpmx[l],av,12,llm[l]],{l,{2,4}}]]-axv(D[axsh,x]av+2axsh pv);
vgd=res3[lv,sourcevdd];vvg=res3[lv,sourcevvd];
Print[{axsh,axd,axv,vgd,vvg,Expand[16891875/32 {16vgd/125,-4vvg/25}],Table[Series[Cancel[D[bmx[l],x]-bpmx[l]],{x,Infinity,1}],{l,{2,4}}]}];

(* 13 — Mixed axial shift in the gravitational equation and cubic dipole *)
ClearAll[ht,yt,ut,a3mix,r3mix,ugmix,outmix];
ht=Total[Table[ci[l]dx[l]tc[l]/4,{l,{2,4,6}}]]-Total[Table[xb[l]cx[l]di[l]tensor[l]/2,{l,{2,4}}]];
yt=-axv/12-ht;ut=5ht;
a3mix=2D[bb axsh,x]yt+Total[Table[di[l]tensor[l](bb amx[l]-2ap pmx[l]+2ex av vmix[l]),{l,{2,4}}]]+Total[Table[2dx[l]tc[l]ex vd(v2[l]+ap av ci[l]),{l,{2,4,6}}]];
r3mix=axsh bb(axv-2ut)/rd+Total[Table[di[l](ba[l]bp amx[l]-2(ba[l]pa pmx[l]+ab[l]D[pmx[l],x]ap)+2ex(ba[l]pv vmix[l]+ab[l]D[vmix[l],x]av)+4ex ap pd av cx[l]ab[l]),{l,{2,4}}]]+Total[Table[2dx[l]ex(bc[l]pd v2[l]+ac[l]D[v2[l],x]vd+2ap pv vd ci[l]ac[l]),{l,{2,4,6}}]];
ugmix=D[a3mix,x]-2x a3mix/rd-2r3mix-axv(D[axsh,x]ap+2axsh pa-2axsh bb/rd)+Total[Table[di[l](rd(2bpmx[l]-D[amx[l],x])pa+2rd bp D[pmx[l],x]+2bb llm[l]pmx[l]-24ap(amx[l]-bmx[l])+llm[l]amx[l]ap/2+ex(2rd pv D[vmix[l],x]+llm[l]av vmix[l]+2(ap-bb)(14-llm[l])av vd cx[l])),{l,{2,4}}]]+Total[Table[dx[l]ex(2rd pd D[v2[l],x]+2kk[l]vd v2[l]+4ap rd pv pd ci[l]),{l,{2,4,6}}]];
outmix=res3[lp,ugmix];
vd3=res3[lv,forceV[pdd,add,bdd,bpdd,vd,2,6]];
Print[{ht,yt,ut,outmix,Expand[-4/5*16891875/32 outmix],vd3}];

End[];

