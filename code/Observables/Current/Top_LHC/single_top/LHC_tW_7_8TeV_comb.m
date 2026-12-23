(* ============================================================
   Observables/Current/Top_LHC/single_top/LHC_tW_7_8TeV_comb.m
   Single top: tW, ATLAS_CMS_7_8TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: arXiv:1902.07158 (ATLAS+CMS, JHEP 05 (2019) 088): combined t + tbar cross sections at 7 TeV, 8 TeV
   SM (best): NLO+NNLL (Kidonakis) (1902.07158)
   Note: experimental errors uncorrelated between energies (their correlation is not published; an approximation); theory errors fully correlated between energies, as in the combination's own treatment of the predictions
   ============================================================ *)

RegisterObs["LHC_tW_7_8TeV_comb", <|
  "Label"        -> "LHC_tW_7_8TeV_comb",
  "Class"        -> "Top_LHC",
  "Subclass"     -> "single_top",
  "Subclasses"   -> {"single_top"},
  "NBins"        -> 2,
  "BinLabels"    -> {"7 TeV", "8 TeV"},
  "SMValue"      -> <|
    "LO"   -> {11.830486651927409, 16.992286454416316},
    "NLO"  -> {11.830486651927409, 16.992286454416316},
    "best" -> {15.74, 22.37}
  |>,
  "Scale"        -> {172.5, 172.5},
  "BSMShift"     -> Lookup[BSMShiftTable, "LHC_tW_7_8TeV_comb", <|"LO" -> <|"Linear" -> ConstantArray[0, 2], "Quadratic" -> ConstantArray[0, 2]|>|>],
  "CorrMat"      -> {{1., 0.}, {0., 1.}},
  "ThCorrMat"    -> {{1., 1.}, {1., 1.}},
  "Measurements" -> <|
    "ATLAS_CMS_7_8TeV" -> <|
      "Central" -> {16.3, 23.1},
      "ExpErr"  -> {4.1, 3.6},
      "ThErr"   -> {1.2224565431948902, 1.5709869509324383}
    |>
  |>
|>];
