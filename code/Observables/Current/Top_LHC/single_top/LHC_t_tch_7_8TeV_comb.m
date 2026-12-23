(* ============================================================
   Observables/Current/Top_LHC/single_top/LHC_t_tch_7_8TeV_comb.m
   Single top: t channel, ATLAS_CMS_7_8TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: arXiv:1902.07158 (ATLAS+CMS, JHEP 05 (2019) 088): combined t + tbar cross sections at 7 TeV, 8 TeV
   SM (best): HATHOR NLO (1902.07158)
   Note: experimental errors uncorrelated between energies (their correlation is not published; an approximation); theory errors fully correlated between energies, as in the combination's own treatment of the predictions
   ============================================================ *)

RegisterObs["LHC_t_tch_7_8TeV_comb", <|
  "Label"        -> "LHC_t_tch_7_8TeV_comb",
  "Class"        -> "Top_LHC",
  "Subclass"     -> "single_top",
  "Subclasses"   -> {"single_top"},
  "NBins"        -> 2,
  "BinLabels"    -> {"7 TeV", "8 TeV"},
  "SMValue"      -> <|
    "LO"   -> {64.18078115398424, 85.38564577068341},
    "NLO"  -> {64.18078115398424, 85.38564577068341},
    "best" -> {63.9, 84.7}
  |>,
  "Scale"        -> {172.5, 172.5},
  "BSMShift"     -> Lookup[BSMShiftTable, "LHC_t_tch_7_8TeV_comb", <|"LO" -> <|"Linear" -> ConstantArray[0, 2], "Quadratic" -> ConstantArray[0, 2]|>|>],
  "CorrMat"      -> {{1., 0.}, {0., 1.}},
  "ThCorrMat"    -> {{1., 1.}, {1., 1.}},
  "Measurements" -> <|
    "ATLAS_CMS_7_8TeV" -> <|
      "Central" -> {67.5, 87.7},
      "ExpErr"  -> {5.7, 5.8},
      "ThErr"   -> {2.8106938645110393, 3.6252586114648424}
    |>
  |>
|>];
