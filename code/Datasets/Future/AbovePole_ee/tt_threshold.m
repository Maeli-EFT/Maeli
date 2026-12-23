(* ============================================================
   Datasets/Future/AbovePole_ee/tt_threshold.m
   Generated file -- do not edit by hand.
   One block per FCC-ee theory scenario (EWPOTheory -> "S0".."S3" = FCCee0..3),
   like the Z/W-pole blocks.
   Reference: see Observables/Future/AbovePole_ee/tt_threshold/FCCee_tt_threshold.m
   ============================================================ *)
If[!ValueQ[DatasetSingletons], DatasetSingletons = {}];
If[!ValueQ[DatasetGroups],     DatasetGroups     = {}];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Future",
  "Class"       -> "AbovePole_ee",
  "Subclass"    -> "tt_threshold",
  "Subclasses"  -> {"tt_threshold"},
  "Name"        -> "ttThreshold-FCCee0",
  "Observables" -> {"FCCee_tt_threshold"},
  "Experiment"  -> "FCCee0"
|>];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Future",
  "Class"       -> "AbovePole_ee",
  "Subclass"    -> "tt_threshold",
  "Subclasses"  -> {"tt_threshold"},
  "Name"        -> "ttThreshold-FCCee1",
  "Observables" -> {"FCCee_tt_threshold"},
  "Experiment"  -> "FCCee1"
|>];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Future",
  "Class"       -> "AbovePole_ee",
  "Subclass"    -> "tt_threshold",
  "Subclasses"  -> {"tt_threshold"},
  "Name"        -> "ttThreshold-FCCee2",
  "Observables" -> {"FCCee_tt_threshold"},
  "Experiment"  -> "FCCee2"
|>];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Future",
  "Class"       -> "AbovePole_ee",
  "Subclass"    -> "tt_threshold",
  "Subclasses"  -> {"tt_threshold"},
  "Name"        -> "ttThreshold-FCCee3",
  "Observables" -> {"FCCee_tt_threshold"},
  "Experiment"  -> "FCCee3"
|>];
