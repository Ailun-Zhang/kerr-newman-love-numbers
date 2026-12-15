(* Absolute-path Get in the official Wolfram Language evaluator. *)
Module[{folder,files,results,flags},
 folder=DirectoryName[$InputFileName];
 files={"local_frame.wl","kerr_projection.wl","flux.wl"};
 results=Get[FileNameJoin[{folder,#}]]&/@files;
 flags=Map[Union[Flatten[#]]==={0}&,results];
 {AssociationThread[files,flags],And@@flags,Length/@(Flatten/@results)}
]
