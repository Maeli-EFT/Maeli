(* ============================================================
   Observables/Current/Top_LHC/single_top/LHC_tW_13TeV.m
   Single top: tW, LHC_13TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: ATLAS e mu: arXiv:2407.15594 (ATLAS, PRD 110 (2024) 072010), e mu: sigma(tW) = 75 +- 1 (stat) +15/-14 (syst) +- 1 (lumi) pb | CMS e mu: arXiv:2208.00924 (CMS, JHEP 07 (2023) 046), e mu, HEPData ins2129461: 79.2 +- 0.9 (stat) +7.7/-8.0 (syst) +- 1.2 (lumi) pb | CMS lepton+jets: arXiv:2109.01706 (CMS, JHEP 11 (2021) 111), one lepton, HEPData ins1917152: 89 +- 4 (stat) +- 12 (syst) pb; events disjoint from e mu, systematics taken uncorrelated with it | experimental errors uncorrelated between the measurements (none published)
   SM (best): 79.3 pb, NLO + soft-gluon corrections (Kidonakis, Yamanaka, arXiv:2102.11300), PDF4LHC21, m_t = 172.5 GeV (quoted in 2407.15594), one prediction for the three measurements
   ============================================================ *)

RegisterObs["LHC_tW_13TeV", <|
  "Label"        -> "LHC_tW_13TeV",
  "Class"        -> "Top_LHC",
  "Subclass"     -> "single_top",
  "Subclasses"   -> {"single_top"},
  "NBins"        -> 3,
  "BinLabels"    -> {"ATLAS e mu sigma(tW)", "CMS e mu sigma(tW)", "CMS lepton+jets sigma(tW)"},
  "SMValue"      -> <|
    "LO"   -> {55.811372729465695, 55.811372729465695, 55.811372729465695},
    "NLO"  -> {55.811372729465695, 55.811372729465695, 55.811372729465695},
    "best" -> {79.3, 79.3, 79.3}
  |>,
  "Scale"        -> {172.5, 172.5, 172.5},
  "BSMShift"     -> Lookup[BSMShiftTable, "LHC_tW_13TeV", <|"LO" -> <|"Linear" -> ConstantArray[0, 3], "Quadratic" -> ConstantArray[0, 3]|>|>],
  "CorrMat"      -> {{0.9999999999999999, 0., 0.}, {0., 1., 0.}, {0., 0., 1.}},
  "ThCorrMat"    -> {{1., 1., 1.}, {1., 1., 1.}, {1., 1., 1.}},
  "Measurements" -> <|
    "LHC_13TeV" -> <|
      "Central" -> {75., 79.2, 89.},
      "ExpErr"  -> {14.568802284333465, 7.9920272772307275, 12.649110640673518},
      "ThErr"   -> {2.874456470360962, 2.874456470360962, 2.874456470360962}
    |>
  |>
|>];
