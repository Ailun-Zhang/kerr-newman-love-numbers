(* Evaluate using Get["axis/check.wl"] from the repository root. *)
Module[{here, horizon, pole, checks},
 here=DirectoryName[ExpandFileName[$InputFileName]];
 horizon=Flatten[Get[FileNameJoin[{here,"arbitrary.wl"}]]];
 pole=Get[FileNameJoin[{here,"endpoints.wl"}]];
 checks={Length[horizon]==63, AllTrue[horizon, (#===0)&],
    AllTrue[Flatten[pole[[{1,2,5}]]], (#===0)&],
    pole[[3]]==192, pole[[4]]==={0}};
 If[And@@checks,{"PASS",Length[horizon],Length[Flatten[pole[[{1,2,5}]]]],pole[[3]]},
   {"FAIL",checks,horizon,pole}]
]
