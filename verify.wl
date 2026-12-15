(* Load with Get["verify.wl"] from the repository root in a fresh kernel.
   Each file has its own tests. Here we check the expected return shapes as well. *)
Module[{root = DirectoryName[ExpandFileName[$InputFileName]], read, flags, add,
        a, failed, j},
  read[name_] := Block[{$Context = "KNTidesTest" <> ToString[++j] <> "`",
                        $ContextPath = {"System`"}},
      Get[FileNameJoin[{root, name <> ".wl"}]]];
  j = 0;
  flags = <||>;
  add[name_, flag_] := AssociateTo[flags, name -> TrueQ[flag]];

  add["axis", read["axis/check"] === {"PASS",63,14,192}];
  a = read["axis/gradient"];
  add["support", Last[a] && Take[a,6] == {0,87,87,180,180,16}];
  add["indicial", read["flow/indicial"] === ConstantArray[0,{3,3}]];
  a = read["flow/zeros"];
  add["mass thresholds", a[[2]] === False && And@@a[[3]] &&
                         a[[5;;7]] == {8841/731621,413/6864,413/6864}];
  a=read["flow/octupole/certify"];
  add["octupoles", a["Pass"] && Length[a["Exact tests"]]==16];
  a=read["flow/transverse/pivots"];
  add["transverse", Last[a] && Take[a,2] == {56,5}];

  a=read["bridge/checks"];
  add["pairing", a[[2]] && a[[3]]=={13,41,5}];
  add["reflection",read["reflection/reflection"]["Passed"]];
  add["static",read["induction/static"]==={10,18,True}];
  add["reconstruction",read["transport/run"]==={20,12,True}];
  add["extremal reconstruction",read["transport/extreme/run"]==={13,7,True}];

  a=read["horizon/run"];
  add["horizon",ListQ[a] && Length[a[[1]]]==8 && And@@Values[a[[1]]] &&
      a[[2]]["Tests"]==200 && Max[a[[2]]["RelativeErrors"]]<10^-60];
  add["reflected wave",read["horizon/extreme/transfer"]["Pass"]];
  add["confluence",read["horizon/extreme/confluence"]["Pass"]];
  add["extremal residues",Last[read["horizon/extreme/stokes"]]];

  add["work",read["work/verify"]["Passed"]];
  add["centering",read["work/loading/center"]["Passed"]];
  a=read["exterior/aligned/checks"];
  add["aligned",Length[a]==15 && And@@Values[a]];
  a=read["frequency/checks"];
  add["frequency",Length[a]==16 && And@@Values[a]];
  a=read["matching/solver/profile"];
  add["profile",a[[{1,2,3,5,8,9,11}]]==={0,1/12,True,0,22631216/2083725,-1414451/2083725,0}];
  a=read["matching/solver/action_profile"];
  add["action",a[[{1,2,7,9,10}]]==={1/12,Pi/16,-128/675,0,0}];

  add["orientation",read["flow/orientation/certify"]==={"PASS",17,{25829440,48229500,12920096,413281352,2378425500}}];
  add["branches",read["flow/orientation/branches"]==={"PASS",1764,{{12,457},{324,385}}}];
  add["metric rank",read["flow/physical/metric_rank"]["Pass"]];
  add["spin calibration",read["flow/physical/komar"]["Pass"]];
  add["pure quadrupole",read["flow/physical/quad_tensor"]["Pass"]];
  add["mass catalog",read["flow/low_mass/certify"]==={"PASS",145,43,23,16,7}];
  add["extra harmonic",read["flow/secular/shape"]==={"PASS",13,6}];
  add["secular",read["flow/secular/certify"]==={"PASS",20,True}];
  add["geometric ring",read["frequency2/checks"]==={"PASS",23}];
  add["orbital action",read["binary/projectors"]==={"PASS",15}];
  add["clock",read["binary/clock"]==={"PASS",23}];
  add["positive sources",read["sources/sources"]==={"PASS",41}];
  failed = Keys[Select[flags,Not]];
  If[failed === {} && Length[flags] == 33, {"PASS",Length[flags]},Failure["Tests",flags]]
]
