(* ============================================================
   Datasets/Current/AbovePole_ee/W_branching.m
   Generated file -- do not edit by hand.
   Leptonic W branching fractions, LEP combination (arXiv:1302.3415 Table E.6).
   One singleton block.
   Reference: see the Observables/ files.
   ============================================================ *)
If[!ValueQ[DatasetSingletons], DatasetSingletons = {}];
If[!ValueQ[DatasetGroups],     DatasetGroups     = {}];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Current",
  "Class"       -> "AbovePole_ee",
  "Subclass"    -> "W_branching",
  "Subclasses"  -> {"W_branching"},
  "Name"        -> "LEP2_W_branching",
  "Observables" -> {"LEP2_W_branching"},
  "Experiment"  -> "LEP"
|>];
