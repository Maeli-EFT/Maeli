(* ============================================================
   Observables/Future/Top_LHC/single_top/LHC_Whel_8_13TeV_proj.m
   Single top: W helicity, LHC_8_13TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: ATLAS 13 TeV: arXiv:2209.14903 (ATLAS, PLB 843 (2023) 137829), t tbar dilepton, unfolded: f0 = 0.684 +- 0.005 (stat) +- 0.014 (syst), fL = 0.318 +- 0.003 +- 0.008; the published total covariance (Table 2) | LHC 8 TeV: arXiv:2005.03799 (ATLAS+CMS, JHEP 08 (2020) 051): F0 = 0.693 +- 0.014, FL = 0.315 +- 0.011, rho = -0.85 | experimental errors uncorrelated between the measurements (none published)
   SM (best): NNLO QCD (Czarnecki, Koerner, Piclum, arXiv:1005.2625), quoted by both papers; F0 and FL errors anti-correlated
   Note: ATLAS 13 TeV: stat correlation taken = total (projection only); LHC 8 TeV: combined total correlation
   HL-LHC 3000 fb^-1 projection: central = SM (best); rates and helicities: stat x
   sqrt(L/3000), syst / 2; normalized shapes: the covariance times f^2 L/3000 + (1 - f^2)/4,
   f^2 = the mean squared stat fraction; theory unchanged
   ============================================================ *)

RegisterObs["LHC_Whel_8_13TeV_proj", <|
  "Label"        -> "LHC_Whel_8_13TeV_proj",
  "Class"        -> "Top_LHC",
  "Subclass"     -> "single_top",
  "Subclasses"   -> {"single_top"},
  "NBins"        -> 2,
  "BinLabels"    -> {"ATLAS 13 TeV F0", "ATLAS 13 TeV FL"},
  "SMValue"      -> <|
    "LO"   -> {0.687, 0.311},
    "NLO"  -> {0.687, 0.311},
    "best" -> {0.687, 0.311}
  |>,
  "Scale"        -> {172.5, 172.5},
  "BSMShift"     -> Lookup[BSMShiftTable, "LHC_Whel_8_13TeV_proj", <|"LO" -> <|"Linear" -> ConstantArray[0, 2], "Quadratic" -> ConstantArray[0, 2]|>|>],
  "StatCorrMat"  -> {{1., -0.3082840372843153}, {-0.3082840372843153, 1.}},
  "SystCorrMat"  -> {{1., -0.3084088600661992}, {-0.3084088600661992, 0.9999999999999998}},
  "ThCorrMat"    -> {{1., -1.}, {-1., 1.}},
  "Measurements" -> <|
    "LHC_8_13TeV" -> <|
      "Central" -> {0.687, 0.311},
      "StatErr" -> {0.0010762589527308626, 0.0006457553716385176},
      "SystErr" -> {0.006846531968814576, 0.0037917673979293615},
      "ThErr"   -> {0.005, 0.005}
    |>
  |>
|>];
