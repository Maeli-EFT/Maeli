(* ============================================================
   Datasets/Current/Top_LHC/ttbb.m
   The t tbar b bbar block (CMS, full phase space).
   Four CMS measurements, one per bin.
   One observable, one bin per measurement, so that the theory errors
   can be correlated (Maeli correlates theory errors within an
   observable only).
   Generated file -- do not edit by hand.
   References in the Observables/ file.
   ============================================================ *)
If[!ValueQ[DatasetSingletons], DatasetSingletons = {}];
If[!ValueQ[DatasetGroups],     DatasetGroups     = {}];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Current",
  "Class"       -> "Top_LHC",
  "Subclass"    -> "ttbb",
  "Subclasses"  -> {"ttbb"},
  "Name"        -> "CMS_ttbb_13TeV_FPS",
  "Observables" -> {"CMS_ttbb_13TeV_FPS"},
  "Experiment"  -> "CMS_13TeV"
|>];
