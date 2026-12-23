(* ============================================================
   Observables/Current/Top_LHC/single_top/CMS_tW_13p6TeV.m
   Single top: tW, CMS_13p6TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: arXiv:2409.06444 (CMS, JHEP 01 (2025) 107), e mu, HEPData ins2827552: 82.3 +- 2.1 (stat) +9.9/-9.7 (syst) +- 3.3 (lumi) pb
   SM (best): approximate N3LO soft-gluon (Kidonakis), PDF4LHC21 (HEPData)
   ============================================================ *)

RegisterObs["CMS_tW_13p6TeV", <|
  "Label"        -> "CMS_tW_13p6TeV",
  "Class"        -> "Top_LHC",
  "Subclass"     -> "single_top",
  "Subclasses"   -> {"single_top"},
  "NBins"        -> 1,
  "BinLabels"    -> {"sigma(tW)"},
  "SMValue"      -> <|
    "LO"   -> {61.78883294665567},
    "NLO"  -> {61.78883294665567},
    "best" -> {87.9}
  |>,
  "Scale"        -> {172.5},
  "BSMShift"     -> Lookup[BSMShiftTable, "CMS_tW_13p6TeV", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>],
  "CorrMat"      -> {{1.}},
  "ThCorrMat"    -> {{1.}},
  "Measurements" -> <|
    "CMS_13p6TeV" -> <|
      "Central" -> {82.3},
      "ExpErr"  -> {10.551777101512334},
      "ThErr"   -> {3.092329219213245}
    |>
  |>
|>];
