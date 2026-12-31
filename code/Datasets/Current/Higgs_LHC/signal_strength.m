(* Generated file (do not edit by hand).
   References: ATLAS_muHiggs_140ifb: arXiv:2608.07332 (126 to 140 fb^-1);
     CMS_muHiggs_138ifb: arXiv:2602.18611 (CMS-HIG-21-018, 138 fb^-1).
   SMEFT theory: our own calculation (linear and quadratic terms). *)
If[!ValueQ[DatasetSingletons], DatasetSingletons = {}];
If[!ValueQ[DatasetGroups],     DatasetGroups     = {}];

AppendTo[DatasetSingletons, <|
  "Era" -> "Current", "Class" -> "Higgs_LHC", "Subclass" -> "signal_strength",
  "Subclasses" -> {"signal_strength"}, "Name" -> "ATLAS_muHiggs_140ifb",
  "Observables" -> {"ATLAS_muHiggs_140ifb"}, "Experiment" -> "ATLAS_140ifb"
|>];

AppendTo[DatasetSingletons, <|
  "Era" -> "Current", "Class" -> "Higgs_LHC", "Subclass" -> "signal_strength",
  "Subclasses" -> {"signal_strength"}, "Name" -> "CMS_muHiggs_138ifb",
  "Observables" -> {"CMS_muHiggs_138ifb"}, "Experiment" -> "CMS_138ifb"
|>];

