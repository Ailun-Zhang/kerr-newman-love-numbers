(* Exact checks of the stored mass-tide polynomials, independent of Python. *)
Module[{dir = DirectoryName[ExpandFileName[$InputFileName]], load, mass, frames, stat,
  number, poly, x, facts, groups, canonical, moment,
  inv, ordered, rows, direct, equatorial, raw, fold, all,
  count, rootCheck, az},
 load[name_] := Import[FileNameJoin[{dir, name<>".json"}], "RawJSON"];
 mass = load["mass"];
 stat = load["static"];
 frames = load["frames"];
 number[t_String] := Module[{s = StringTrim[t], v},
   If[!StringMatchQ[s, RegularExpression["-?[0-9]+(/[0-9]+)?"]], Throw["number"]];
   v = FromDigits /@ StringSplit[StringTrim[s, "-"],"/"];
   If[StringStartsQ[s,"-"],-1,1] First[v]/If[Length[v]==1,1,Last[v]]];
 poly[terms_] := FromDigits[Reverse[number /@ terms],x];
 moment[{l_,m_}] := (l+m)! (l-m)!/(l! Binomial[2l,l]/2^l)^2;
 inv[v_] := Sort[{First[#],-Last[#]}& /@ v];
 canonical[v_] := First@Sort[{Sort[v],inv[v]}];
 all = {{2,2,2,2},{2,2,3,3},{2,2,2,4}};
 rows[family_] := DeleteDuplicates@Flatten[Table[
    With[{d=DeleteCases[family,k,1,1]},
      Table[If[Abs[Total[v]]<=k, {canonical[Transpose[{d,v}]],k}, Nothing],
            {v,Tuples[Range[-#,#]& /@ d]}]], {k,DeleteDuplicates[family]}],1];
 az[{v_,k_}] := With[{w=v[[All,2]]},
   Which[Min[Abs[Total /@ Subsets[w,{2,3}]]]==0,"zero",
         MemberQ[v,{3,0}],"odd",
         Min[Abs[Total /@ Subsets[w,{2,3}]]]==1,"transverse",True,"direct"]];
 count = Table[Lookup[Counts[az /@ rows[f]],{"zero","odd","transverse","direct"},0],{f,all}];
 rootCheck[p_] := If[p===0,-1,
   CountRoots[p,{x,0,1}] - Exponent[p,x,Min] - Exponent[Expand[p/.x->x+1],x,Min]];
 raw = poly[#["alpha"]]& /@ mass;
 fold = poly[#["folded"]]& /@ mass;
 ordered = Table[With[{v=Append[r["applied"],{First[r["measured"]],-Last[r["measured"]]}]},
    With[{g=canonical[v]},
     {g,If[g===Sort[v],-1,1] Last[r["measured"]] moment[r["measured"]] r["norm"] *
      Count[g, If[g===Sort[v],Last[v], Last[inv[{Last[v]}]]]] poly[r["folded"]]}]],
     {r,mass}];
 groups = GroupBy[ordered, First -> Last, Total];
 direct = Pick[fold,Lookup[mass,"status"],"direct"];
 equatorial = Pick[fold,Lookup[mass,"equatorial"],True];
 facts = <|
  "Inventory" -> (count === {{10,0,2,0},{51,8,20,1},{33,0,15,5}}),
  "Support" -> (Length[mass]==43 && Length[frames]==23 && Length[stat]==43),
  "Angular sums" -> (Length[groups]==16 && AllTrue[Values[groups],Expand[#]===0&]),
  "Transfer" -> And@@Table[With[{l=First[mass[[j]]["measured"]],m=Last[mass[[j]]["measured"]]},
     Expand[raw[[j]] 4^l (l+2)! (l-2)! l!^2/((2l+1)! (2l)!) *
      Product[1+(m^2/k^2-1)x,{k,l}] - poly[mass[[j]]["pieces"][ToString[l]]]]===0],
     {j,Length[mass]}],
  "Raw zeros" -> (Sort[rootCheck /@ raw] === Join[ConstantArray[-1,9],ConstantArray[0,27],ConstantArray[1,7]]),
  "Solid zeros" -> (Sort[rootCheck /@ fold] === Join[ConstantArray[-1,7],ConstantArray[0,29],ConstantArray[1,7]]),
  "Direct" -> (Length[direct]==6 && Max[rootCheck /@ direct]==0),
  "Equatorial" -> (Length[equatorial]==10 && Count[rootCheck /@ equatorial,1]==3),
  "Static tilt" -> (Count[Lookup[stat,"tilt"],Except["0"]]==12 &&
     And@@MapThread[(#1/.x->0)==number[#2["static"]]+number[#2["tilt"]]&,{raw,stat}]),
  "Common factor" -> And@@MapThread[
    Switch[#2["family"],"2222",FreeQ[Cancel[#1/((4-3x)(1+3x))],x],
                        "2224",FreeQ[Cancel[#1/(x (4-3x)(1+3x))],x],_,True]&,{fold,mass}]
 |>;
 If[And@@Values[facts], {"PASS",145,43,23,16,7}, Failure["LowMass",facts]]
]
