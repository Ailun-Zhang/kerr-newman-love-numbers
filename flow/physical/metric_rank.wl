(* Rank certificate from the direct metric growths only.
   Signed azimuth input amplitudes follow MIXED.md, x = a^2/(M^2-Q^2). *)
Module[{file, raw, number, rational, term, polynomial, block, x, q, w, az, ax,
        real, imag, determinants, tests, bernstein, minima, kernel, pass},
  file = FileNameJoin[{DirectoryName[ExpandFileName[$InputFileName]], "kn_4d_rows.json"}];
  raw = Import[file,"RawJSON"];
  number[s_] := If[StringStartsQ[s,"-"], -FromDigits[StringDrop[s,1]], FromDigits[s]];
  rational[s_] := Divide @@ PadRight[number /@ StringSplit[s,"/"],2,1];
  term[{k_,j_,c_}] := rational[c] (-(1-q^2)x)^(k/2) q^j;
  polynomial[entry_] := Total[term /@ entry];

  (* Inputs (1+q w, w+q) for the quadrupoles and (1,q), (q,1)
     for the two unit octupoles. Each transformation contributes 1-q^2. *)
  block[label_] := Module[{field},
    field = Total[KeyValueMap[Function[{key,entry},
        (1+q w)^StringCount[StringTake[key,2],"G"]
        (q+w)^StringCount[StringTake[key,2],"V"]
        Outer[Times, polynomial /@ {entry["g"],entry["e"]},
              If[StringEndsQ[key,"G"], {1,q}, {q,1}]]],raw[label]]];
    Map[Cancel[31185 #/(8 (1-q^2)^4)]&,field,{2}]];
  az = block["A"];
  ax = block["B"];
  real = az - 2 ax;
  imag = -az - 2 ax;
  determinants = Expand[{Det[real], Det[imag]}];
  tests = Join[{determinants[[1]] /. x->0, -(determinants[[1]] /. x->1)},
               Coefficient[determinants[[2]],x,#]& /@ Range[0,2]];
  (* Transform the square [-1,1]^2 to a unit square. *)
  bernstein[f_] := Module[{y,z,h,i,j,k,t},
    h = Expand[f /. {q->2y-1, w->2z-1}];
    If[Exponent[h,y] > 2 || Exponent[h,z] > 4, Return[-1]];
    Min[Table[Sum[Coefficient[Coefficient[h,y,k],z,t]
                 Binomial[i,k] Binomial[j,t]/(Binomial[2,k]Binomial[4,t]),
                 {k,0,i},{t,0,j}],{i,0,2},{j,0,4}]]];
  minima = bernstein /@ tests;
  kernel = Factor[determinants[[1]] /. {q->0,w->0}];
  pass = minima == {25829440,48229500,12920096,413281352,2378425500} &&
         Expand[kernel - 4480 (56-179x)(114+899x)] === 0 &&
         Max[Exponent[#,x]& /@ determinants] == 2;
  <|"Pass" -> pass, "Minima" -> minima, "Kerr zero" -> 56/179|>]
