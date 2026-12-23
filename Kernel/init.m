(* Loads Maeli for  << Maeli`  (equivalent to Get["Maeli/Maeli.m"]), when the folder Maeli is in the Wolfram
   Applications folder or in another folder of $Path. Part of Maeli: see the notice in Maeli.m. *)
Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName]], "Maeli.m"}]];
(* the context Maeli` registered as loaded, so that Needs["Maeli`"] loads it once and without a message (the
   functions themselves are in Global`) *)
BeginPackage["Maeli`"]; EndPackage[];
