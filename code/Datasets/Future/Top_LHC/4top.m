(* ============================================================
   Datasets/Future/Top_LHC/4top.m
   Four-top block: HL-LHC 3 ab^-1 projection of the two Current bins.
   One observable with a bin per experiment, so that the theory errors
   (one SM prediction) are fully correlated (Maeli correlates theory
   errors within an observable only).
   Generated file -- do not edit by hand.
   References in the Observables/ file.
   ============================================================ *)
If[!ValueQ[DatasetSingletons], DatasetSingletons = {}];
If[!ValueQ[DatasetGroups],     DatasetGroups     = {}];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Future",
  "Class"       -> "Top_LHC",
  "Subclass"    -> "4top",
  "Subclasses"  -> {"4top"},
  "Name"        -> "LHC_tttt_13TeV_proj",
  "Observables" -> {"LHC_tttt_13TeV_proj"},
  "Experiment"  -> "LHC_13TeV"
|>];
