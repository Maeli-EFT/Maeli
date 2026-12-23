(* Generated file (do not edit by hand).
   References: HL-LHC projections (3 ab^-1) of the measurements of
     ATLAS-CONF-2025-006 (140 fb^-1): ATLAS_muHiggs_3000ifb;
     arXiv:2602.18611 (CMS-HIG-21-018, 138 fb^-1): CMS_muHiggs_3000ifb.
   SMEFT theory: our own calculation (linear and quadratic terms). *)
If[!ValueQ[DatasetSingletons], DatasetSingletons = {}];
If[!ValueQ[DatasetGroups],     DatasetGroups     = {}];

AppendTo[DatasetSingletons, <|
  "Era" -> "Future", "Class" -> "Higgs_LHC", "Subclass" -> "signal_strength",
  "Subclasses" -> {"signal_strength"}, "Name" -> "ATLAS_muHiggs_3000ifb",
  "Observables" -> {"ATLAS_muHiggs_3000ifb"}, "Experiment" -> "ATLAS_3000ifb"
|>];

AppendTo[DatasetSingletons, <|
  "Era" -> "Future", "Class" -> "Higgs_LHC", "Subclass" -> "signal_strength",
  "Subclasses" -> {"signal_strength"}, "Name" -> "CMS_muHiggs_3000ifb",
  "Observables" -> {"CMS_muHiggs_3000ifb"}, "Experiment" -> "CMS_3000ifb"
|>];

