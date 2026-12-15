(* Small independent identities for the drifting-spin protocol, M=1. *)
Module[{u, x, k, h, mu, ct, cr, rate, raw, coupling, f20, f31, f22, fbar, c, y, R,
        beta, w, b, sigma, aligned, other, checks, amp, roots, fodd,g0,gR,gI,xyz,X,Y,Z,phi,tidal,H2,U2,K2,B2,raw2,b2,a2,delta,omega,quad,nu,ratesValid},
 h = 8/105;
 k = -3 u h (1-8 u^2)(1-5 u^2/4);
 rate = -512 u(1-3u^2)/45;
 mu = 5 Integrate[(1-y^2)^2,{y,-1,1}]/2;
 ct = 512 u(1-3 u^2)/15;
 cr = 1024 u(1-3 u^2)/15;
 raw = (896+155072u^2)/1485-512 u^3/315;
 beta = -135451648 u^8/231525+4962304 u^7/10395+394220672 u^6/1157625
        -2534144 u^5/5775+147099136 u^4/1157625+71168 u^3/1575
        -24576 u^2/1225 + 2048 u/7425;
 coupling = (raw+(raw/.u->-u))/2;
 fodd = (beta-(beta/.u->-u))/2;
 c[l_,m_] := Module[{aux,t,g},
    aux=Expand[LegendreP[l,t]];
    g=Sum[Coefficient[aux,t,j](1-y^2)^((j-m)/2) Binomial[j,(j-m)/2]/2^j,
      {j,m,l,2}];
    Coefficient[Expand[g],y,l-m]];
 {f20,f22,f31,fbar}={c[2,0],c[2,2],c[3,1],c[3,3]};
 aligned=(1568+6032u^2)/1485;
 other=-128 f20 f22 f31 (7-44u^2)/1485+128 f22^2 f31 (14+443u^2)/4455;
 amp=Factor[other+f20^2 fbar aligned+f22^2 fbar coupling];
 b=Factor[-2 k(other+f20^2 fbar aligned)+f22^2 fbar fodd];
 
 xyz={X,Y,Z};
 phi=g0(Z^2-(X^2+Y^2+Z^2)/3)+(gR+I gI)(X+I Y)^2+(gR-I gI)(X-I Y)^2;
 tidal=Table[D[phi,xyz[[j]],xyz[[n]]],{j,3},{n,3}];
 H2=Expand[2 Tr[tidal.tidal]+tidal[[3,3]]^2];
 U2=512u^2(g0^2/81+(gR^2+gI^2)/9);
 K2=-16u (1-3u^2)/15;
 raw2=512u^2/9-1024u^3/945;
 B2=270903296u^6/496125-16384u^5/45+7788544u^4/1488375+16384u^3/135-32768u^2/525;
 quad=Factor[f22 U2/.{g0->f20,gR->f22,gI->0}];
 a2=512u^2/81;
 b2=-16384u^5/405+16384u^3/1215;
 delta=512 u^3/945;
 omega=16u(45360+132277u^2)/99225;
 checks = {
   H2-64(g0^2/9+gR^2+gI^2),U2-8u^2 H2/9,
   quad-13u^2/3,
   b2+2K2 a2,
   (-2K2 quad/.u->I x)+416I x^3(1+3x^2)/45,
   (-2K2 U2/.u->I x)+256I x^3(1+3x^2)H2/135,
   (B2-(B2/.u->-u))/2+2K2(512u^2/9),
   raw2+2delta-512u^2/9,
   raw+3delta-coupling,
   B2+2K2(512u^2/9)-8 omega K2,
   beta+2k coupling-12 omega k,
   ct+3rate, cr+6rate, rate+2mu 4u (8/15)(1-3u^2),
   fodd+2 k coupling,
   beta+2 k coupling-64u (45360+132277u^2) k/33075,
   amp-37u^2/8,
   b-37u^3 (4-5u^2)(1-8u^2)/70,
   (b/.u->I x)+37 I x^3(4+5x^2)(1+8x^2)/70,
   (w+sigma Log[R])+(2-sigma)Log[R]-(w+2Log[R])
 };
 nu=4u^2 H2/9;
 ratesValid = And[
   Expand[-2 K2 U2+4nu K2]===0,
   Expand[(nu/.{g0->f20,gR->f22,gI->0})-52u^2/9]===0];
 roots=Reduce[0<x<1 && Expand[(b/.u->I x)/I]==0,x,Reals];
 If[Expand[checks]===ConstantArray[0,Length[checks]] && roots===False && ratesValid &&
    {f20,f22,f31,fbar}=={-3/4,3/8,-15/16,5/16},
    {"PASS",Length[checks],True}, Failure["SecularTests",<|"residuals"->Expand[checks]|>]]
]
