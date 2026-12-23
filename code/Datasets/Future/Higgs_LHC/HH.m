(* ============================================================
   Datasets/Future/Higgs_LHC/HH.m
   Di-Higgs singleton blocks. Generated file -- do not edit by hand.
   References in each Observables/ file.
   ============================================================ *)

If[!ValueQ[DatasetSingletons], DatasetSingletons = {}];
If[!ValueQ[DatasetGroups],     DatasetGroups     = {}];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Future",
  "Class"       -> "Higgs_LHC",
  "Subclass"    -> "HH",
  "Subclasses"  -> {"HH"},
  "Name"        -> "HLLHC_diHiggs_14TeV",
  "Observables" -> {"HLLHC_diHiggs_14TeV"},
  "Experiment"  -> "HLLHC"
|>];
