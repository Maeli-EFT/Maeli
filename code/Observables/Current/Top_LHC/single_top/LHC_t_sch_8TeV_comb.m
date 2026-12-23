(* ============================================================
   Observables/Current/Top_LHC/single_top/LHC_t_sch_8TeV_comb.m
   Single top: s channel, ATLAS_CMS_7_8TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: arXiv:1902.07158 (ATLAS+CMS, JHEP 05 (2019) 088): combined t + tbar cross sections at 8 TeV
   SM (best): NLO+NNLL (1902.07158)
   ============================================================ *)

RegisterObs["LHC_t_sch_8TeV_comb", <|
  "Label"        -> "LHC_t_sch_8TeV_comb",
  "Class"        -> "Top_LHC",
  "Subclass"     -> "single_top",
  "Subclasses"   -> {"single_top"},
  "NBins"        -> 1,
  "BinLabels"    -> {"8 TeV"},
  "SMValue"      -> <|
    "LO"   -> {3.9523022518181055},
    "NLO"  -> {3.9523022518181055},
    "best" -> {5.61}
  |>,
  "Scale"        -> {172.5},
  "BSMShift"     -> Lookup[BSMShiftTable, "LHC_t_sch_8TeV_comb", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>],
  "CorrMat"      -> {{1.}},
  "ThCorrMat"    -> {{1.}},
  "Measurements" -> <|
    "ATLAS_CMS_7_8TeV" -> <|
      "Central" -> {4.9},
      "ExpErr"  -> {1.4},
      "ThErr"   -> {0.22}
    |>
  |>
|>];
