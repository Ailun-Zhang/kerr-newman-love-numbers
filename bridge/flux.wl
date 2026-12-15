(* Exact stationary Maxwell quotient pairing and EF-to-BL Wronskians.
   x>b=1 exterior shifted radius with Delta>0 and A!=0 at the initial sphere;
   u=i a nonzero in the intermediate total derivative; lambda_t,lambda_h >0. *)
Module[{xx,yy,uu,mm,ss,dd,aa,sg,rr,ll,kk,tt,ff,kh,kt,at,ah,pt,ph,dp,dq,
        p2,q2,dt,dh,chi,ax,ay,primitive,rest,wr,wt,identity,z0,z1,dy,
        test0,test1,phys0,phys1,bl,con,op,norm,proof,sign,gn,sm,x0,lf},
 ss=1-yy^2;dd=xx^2-1-uu^2;aa=dd+uu^2 ss;rr=xx+1;sg=rr^2-uu^2 yy^2;
 kt=ss at-mm tt;kh=ss ah-mm ff;
 dy[w_]:=D[w,yy]+at D[w,tt]+ah D[w,ff]+
   (2yy at-(ll-mm^2/ss)tt) D[w,at]/ss+(2yy ah-(kk-mm^2/ss)ff)D[w,ah]/ss;
 p2=(ll pt+2uu mm dp)/dd;q2=(kk ph-2uu mm dq)/dd;
 z0=tt pt-uu kt dp/ll;z1=ff ph+uu kh dq/kk;
 dt=tt dp-uu kt p2/ll;dh=ff dq+uu kh q2/kk;
 (* The conjugate Maxwell components give V_t=T/(2(r+uy)), V_h=V/(2(r-uy)). *)
 chi=-2I uu yy/sg;
 norm=1/(rr+uu yy)-1/(rr-uu yy)+I D[chi,xx]sg/aa;
 ax=dd/aa (z0 dh-dt z1+(2uu mm/dd+norm)z0 z1);
 primitive=(tt ff pt ph-dd z0 z1/aa)/uu;
 rest=kt kh(ll pt dq-kk dp ph+2uu mm dp dq)/(ss ll kk);
 identity=Factor[Together[ax-dy[primitive]-rest]];
 wr=dd(pt(kk dq-(2xx+2uu mm)q2)/(dd kk)-dp q2/kk)+(2xx+2uu mm)pt q2/kk;
 wt=Factor[Together[wr-(pt dq-dp ph+2uu mm dp dq/kk)]];
 bl=Factor[Together[
      dd((dd^sm test0)(phys1-uu mm phys0/dd)-
       dd^sm(test1+(2xx sm+uu mm)test0/dd)phys0)+
       (2xx sm+2uu mm) dd^sm test0 phys0-dd^(sm+1)(test0 phys1-test1 phys0)]];
 (* Check conservation of the projected Wronskian for arbitrary spin s. *)
 con=Module[{pot,v1,v2,R1,R2},
   pot=(lf-sm)(lf+sm+1);
   R1=(-(2xx(1-sm)-2uu mm)test1+(lf+sm)(lf-sm+1)test0)/dd;
   R2=(-(2xx(1+sm)+2uu mm)phys1+pot phys0)/dd;
   Factor[Together[2xx(test0 phys1-test1 phys0)+dd(test0 R2-R1 phys0)+
      2sm test0 phys0+(2xx sm+2uu mm)(test1 phys0+test0 phys1)]]];
 {Factor[Together[norm+2uu yy/aa]],identity,wt,bl,con}
]
