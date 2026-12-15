(* Evaluate Get["run.wl"] from this folder. *)
Module[{folder,first,second,result},
  folder=DirectoryName[ExpandFileName[$InputFileName]];
  first=Get[FileNameJoin[{folder,"verify_extreme.wl"}]];
  second=Get[FileNameJoin[{folder,"propagate.wl"}]];
  result={Length[first],Length[second],And@@Join[Values[first],Values[second]]};
  Print["Extremal reconstruction checks ",result];
  If[result=!={13,7,True},Return[$Failed]];
  result
]
