(* Run the four local checks from the directory containing this file. *)
Module[{base = DirectoryName[$InputFileName], files, results, status},
  files = {"solid31.wl", "torque.wl", "work.wl", "ray31.wl"};
  results = AssociationMap[Get[FileNameJoin[{base, #}]] &, files];
  status = AssociationMap[TrueQ[results[#]["Passed"]] &, files];
  If[!And @@ Values[status], Return[Failure["WorkChecks", results]]];
  <|"Passed" -> True, "Checks" -> status, "Positive node" -> results["ray31.wl"]["chi*"],
    "Quadrature at node" -> results["ray31.wl"]["quadrature at root"]|>
]
