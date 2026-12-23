(* ============================================================
   Observables/Current/Top_LHC/single_top/LHC_t_tch_5TeV.m
   Single top: t channel, LHC_5TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: ATLAS: arXiv:2310.01518 (ATLAS, PLB 854 (2024) 138726): sigma(tq), sigma(tbar q); their correlation from the sum, R_t and corr(sum, R_t) = -30 % | CMS: arXiv:2603.13592 (CMS, JHEP 08 (2026) 223), abstract: sigma(tq) = 17.7 +2.9/-2.7 (stat) +2.6/-2.4 (syst) +- 0.3 (lumi) pb, sigma(tbar q) = 6.7 +2.4/-1.6 +2.1/-2.5 +- 0.1 pb; correlation HEPData ins3129475 (separate fit) | experimental errors uncorrelated between the measurements (none published)
   SM (best): MCFM NNLO, m_t = 172.5 GeV (both 5.02 TeV papers), one prediction for both experiments; theory rho(t, tbar) = 0.0822 from its R_t = 2.03 +0.06/-0.07
   Note: ATLAS: rho(t, tbar) = 0.1687 by error propagation; CMS: rho(t, tbar) = 0.35207 (HEPData, signal strengths)
   ============================================================ *)

RegisterObs["LHC_t_tch_5TeV", <|
  "Label"        -> "LHC_t_tch_5TeV",
  "Class"        -> "Top_LHC",
  "Subclass"     -> "single_top",
  "Subclasses"   -> {"single_top"},
  "NBins"        -> 4,
  "BinLabels"    -> {"ATLAS sigma(tq)", "ATLAS sigma(tbar q)", "CMS sigma(tq)", "CMS sigma(tbar q)"},
  "SMValue"      -> <|
    "LO"   -> {20.152356125699367, 9.720752019935022, 20.152356125699367, 9.720752019935022},
    "NLO"  -> {20.152356125699367, 9.720752019935022, 20.152356125699367, 9.720752019935022},
    "best" -> {20.3, 10., 20.3, 10.}
  |>,
  "Scale"        -> {172.5, 172.5, 172.5, 172.5},
  "BSMShift"     -> Lookup[BSMShiftTable, "LHC_t_tch_5TeV", <|"LO" -> <|"Linear" -> ConstantArray[0, 4], "Quadratic" -> ConstantArray[0, 4]|>|>],
  "CorrMat"      -> {{1., 0.16866235304144736, 0., 0.}, {0.16866235304144736, 1., 0., 0.}, {0., 0., 1., 0.35207}, {0., 0., 0.35207, 1.}},
  "ThCorrMat"    -> {{1., 0.08222495894909675, 1., 0.08222495894909675}, {0.08222495894909675, 1., 0.08222495894909675, 1.}, {1., 0.08222495894909675, 1., 0.08222495894909675}, {0.08222495894909675, 1., 0.08222495894909675, 1.}},
  "Measurements" -> <|
    "LHC_5TeV" -> <|
      "Central" -> {19.8, 7.3, 17.7, 6.7},
      "ExpErr"  -> {4.330415684434925, 3.412477106150311, 3.765634076752546, 3.049590136395381},
      "ThErr"   -> {0.45, 0.25, 0.45, 0.25}
    |>
  |>
|>];
