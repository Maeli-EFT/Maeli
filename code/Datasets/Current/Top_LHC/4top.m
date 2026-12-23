(* ============================================================
   Datasets/Current/Top_LHC/4top.m
   Four-top block: CMS (138 fb^-1) and ATLAS (140 fb^-1), one bin each.
   One observable with a bin per experiment, so that the theory errors
   (one SM prediction) are fully correlated (Maeli correlates theory
   errors within an observable only).
   Generated file -- do not edit by hand.
   References in the Observables/ file.
   ============================================================ *)
If[!ValueQ[DatasetSingletons], DatasetSingletons = {}];
If[!ValueQ[DatasetGroups],     DatasetGroups     = {}];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Current",
  "Class"       -> "Top_LHC",
  "Subclass"    -> "4top",
  "Subclasses"  -> {"4top"},
  "Name"        -> "LHC_tttt_13TeV",
  "Observables" -> {"LHC_tttt_13TeV"},
  "Experiment"  -> "LHC_13TeV"
|>];
