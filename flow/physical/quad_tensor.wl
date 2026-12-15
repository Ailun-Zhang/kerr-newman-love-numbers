(* 11PN counting for a local cubic quadrupole response on Kerr.
   Real symmetric trace-free E with the spin along its z eigenaxis. *)
Module[{p,q,h,e,x,y,z,g0,g2,gbar,r2,potential,xyz,field,tensor,
        invariant,squares,m,chi,kk,growth,decay,axis,rows,reparam,
        spinRate,delta,pass},
  g0=-3(p+q)/4;
  g2=(p-q-2 I h)/8;
  gbar=(p-q+2 I h)/8;
  xyz={x,y,z};
  r2=xyz.xyz;
  potential=g0 (z^2-r2/3)+g2 (x+I y)^2+gbar (x-I y)^2;
  field=Table[D[potential,i,j],{i,xyz},{j,xyz}];
  tensor={{p,h,0},{h,q,0},{0,0,-p-q}};
  invariant=2 Tr[tensor.tensor]+tensor[[3,3]]^2;
  squares=g2 gbar + g0^2/9;
  kk=-16 I m^5 chi(1+3 chi^2)/15;
  growth=-512m^4 chi^2 g2 squares/9;
  decay=-2 kk growth;
  axis={p->2e,q->-e,h->0};
  (* Separate control. Rescaling the prescribed amplitude by a spin-dependent
     factor and holding the new parameter fixed lets the physical tide drift. *)
  reparam=(1+3 chi^2)^(-65/108);
  spinRate=-8 m^3 e^2 chi(1+3 chi^2)/5;
  delta=-4m kk (g2/.axis) spinRate D[reparam,chi]/reparam;
  rows=<|
    "Hessian"->(field===tensor || Expand[field-tensor]===ConstantArray[0,{3,3}]),
    "Real angle"->(ComplexExpand[Conjugate[g2]]===Expand[gbar] ||
                   Expand[ComplexExpand[Conjugate[g2]]-gbar]===0),
    "Weights"->(Expand[64 squares-invariant]===0),
    "Positive form"->(Expand[invariant-4(p+q)^2-(p-q)^2-4h^2]===0),
    "Full tensor"->(Expand[decay-16m^4 chi^2 kk g2 invariant/9]===0),
    "One equatorial tide"->(Expand[(potential/.axis)-e(3x^2-r2)/2]===0),
    "Equatorial growth"->(Expand[(growth/.axis)+13m^4 chi^2 e^3/3]===0),
    "Equatorial decay"->(Expand[(decay/.axis)+416 I m^9 chi^3(1+3chi^2)e^3/45]===0),
    "Amplitude control"->(Together[delta+(decay/.axis)]===0)
  |>;
  pass=And@@Values[rows];
  <|"Pass"->pass,"Checks"->rows|>]
