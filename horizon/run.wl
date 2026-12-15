Module[{base=DirectoryName[$InputFileName],read,z,fre,an,ho,ch,ma,sp,rc,ef,answers},
 read[name_]:=Block[{$ContextPath={"System`"}},Get[FileNameJoin[{base,name<>".wl"}]]];
 z[x_]:=AllTrue[Flatten[{x}],TrueQ[#===0]&];
 fre=read["frequency"];an=read["knlog"];ho=read["horizon"];ch=read["charged_horizon"];
 ma=read["magnetic_clock"];sp=read["spin_dressing"];rc=read["connection"];ef=read["response"];
 answers=<|"Frequency"->z[fre],"Radial projection"->(z[Take[an,3]]&&Last[an]===-16/45),
 "Horizon (last item is the nonzero spin density)"->z[Most[ho]],
 "Electrovac (items 6 and 7 are applied fields)"->z[ch[[{1,2,3,4,5,8,9,10,11}]]],
 "Magnetic field"->z[ma],"Spin dressing"->(z[sp[[{1,4}]]]&&sp[[2]]=={6,-7,6,0}),
 "Radial connection"->(And@@rc["Checks"]),"Quadrupole"->(z[ef[[{1,2,7,8}]]]&&ef[[{5,6}]]=={-146/225,-73/225})|>;
 If[!TrueQ[And@@Values[answers]],Print[answers];$Failed,{answers,rc}]]
