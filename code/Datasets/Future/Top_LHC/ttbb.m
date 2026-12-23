(* ============================================================
   Datasets/Future/Top_LHC/ttbb.m
   The t tbar b bbar block (CMS, full phase space).
   HL-LHC 3 ab^-1 projection of bins 1-3 of the Current block.
   One observable, one bin per measurement, so that the theory errors
   can be correlated (Maeli correlates theory errors within an
   observable only).
   Generated file -- do not edit by hand.
   References in the Observables/ file.
   ============================================================ *)
If[!ValueQ[DatasetSingletons], DatasetSingletons = {}];
If[!ValueQ[DatasetGroups],     DatasetGroups     = {}];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Future",
  "Class"       -> "Top_LHC",
  "Subclass"    -> "ttbb",
  "Subclasses"  -> {"ttbb"},
  "Name"        -> "CMS_ttbb_13TeV_FPS_proj",
  "Observables" -> {"CMS_ttbb_13TeV_FPS_proj"},
  "Experiment"  -> "CMS_13TeV"
|>];
