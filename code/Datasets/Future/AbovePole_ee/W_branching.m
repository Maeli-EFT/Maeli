(* ============================================================
   Datasets/Future/AbovePole_ee/W_branching.m
   Generated file -- do not edit by hand.
   Leptonic W branching fractions at FCC-ee (FCC note doi:10.17181/n2emg-43f06, Table 6),
   one singleton block per theory scenario (EWPOTheory -> "S0".."S3" = experiments FCCee0..3), all the same.
   Reference: see the Observables/ files.
   ============================================================ *)
If[!ValueQ[DatasetSingletons], DatasetSingletons = {}];
If[!ValueQ[DatasetGroups],     DatasetGroups     = {}];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Future",
  "Class"       -> "AbovePole_ee",
  "Subclass"    -> "W_branching",
  "Subclasses"  -> {"W_branching"},
  "Name"        -> "Wbranching-FCCee0",
  "Observables" -> {"FCCee_W_branching"},
  "Experiment"  -> "FCCee0"
|>];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Future",
  "Class"       -> "AbovePole_ee",
  "Subclass"    -> "W_branching",
  "Subclasses"  -> {"W_branching"},
  "Name"        -> "Wbranching-FCCee1",
  "Observables" -> {"FCCee_W_branching"},
  "Experiment"  -> "FCCee1"
|>];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Future",
  "Class"       -> "AbovePole_ee",
  "Subclass"    -> "W_branching",
  "Subclasses"  -> {"W_branching"},
  "Name"        -> "Wbranching-FCCee2",
  "Observables" -> {"FCCee_W_branching"},
  "Experiment"  -> "FCCee2"
|>];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Future",
  "Class"       -> "AbovePole_ee",
  "Subclass"    -> "W_branching",
  "Subclasses"  -> {"W_branching"},
  "Name"        -> "Wbranching-FCCee3",
  "Observables" -> {"FCCee_W_branching"},
  "Experiment"  -> "FCCee3"
|>];
