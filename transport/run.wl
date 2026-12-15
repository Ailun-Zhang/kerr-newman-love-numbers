(* Run with wolframscript -file run.wl or Get["run.wl"]. *)
Module[{folder, basic, coupled, result, failed},
  folder=DirectoryName[ExpandFileName[$InputFileName]];
  basic=Get[FileNameJoin[{folder,"verify.wl"}]];
  coupled=Get[FileNameJoin[{folder,"coupled.wl"}]];
  result={Length[basic],Length[coupled],And@@Join[Values[basic],Values[coupled]]};
  Print["Exact transport checks ",result];
  If[result=!={20,12,True},
     failed=Select[Join[basic,coupled],!TrueQ[#]&];
     Print["FAILED ",failed];
     Return[$Failed]];
  result
]
