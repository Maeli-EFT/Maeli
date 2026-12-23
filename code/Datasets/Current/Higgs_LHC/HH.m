(* ============================================================
   Datasets/Current/Higgs_LHC/HH.m
   Di-Higgs singleton blocks. Generated file -- do not edit by hand.
   References in each Observables/ file.
   ============================================================ *)

If[!ValueQ[DatasetSingletons], DatasetSingletons = {}];
If[!ValueQ[DatasetGroups],     DatasetGroups     = {}];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Current",
  "Class"       -> "Higgs_LHC",
  "Subclass"    -> "HH",
  "Subclasses"  -> {"HH"},
  "Name"        -> "LHC_diHiggs_runII",
  "Observables" -> {"LHC_diHiggs_runII"},
  "Experiment"  -> "ATLASCMS_13TeV"
|>];
