Module[{a,q,Rr,m,dm,da,dq,dr,AA,d,ro,kk,raw,res,cc,ss,h,b0,bs,mt,bs0,omt,om,e,g,bb},
(* GMP and Astorino: fixed area, physical angular momentum and electric charge.
   Derivatives are per unit magnetic field at B=0. *)
 AA=Rr^2+a^2;m=(AA+q^2)/(2Rr);d=Rr-m;
 dm=-a q;da=q(a^2+q^2)/m;dq=-2m a;dr=-a da/Rr;
 raw=(da-2q Rr)/AA;
 kk=(dr-dm)/d;
 res=Map[Together,{m da+a dm-q^3,dq+2m a,2Rr dr+2a da,2d dr-2Rr dm+2a da+2q dq,raw+q Rr^2/(m AA),kk-a q/m,raw-a kk/AA+q/m}];
 cc=(1+h^2)/(1-h^2);ss=2h/(1-h^2);omt=2a(cc g-ss e);bs=(bb+ss omt)/cc;
 {res,Factor[cc omt-ss bs-2a(g-ss e/cc)+ss bb/cc],Factor[cc bs-ss omt-bb]}
]
