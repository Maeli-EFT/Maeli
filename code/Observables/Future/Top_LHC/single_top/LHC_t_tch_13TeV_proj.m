(* ============================================================
   Observables/Future/Top_LHC/single_top/LHC_t_tch_13TeV_proj.m
   Single top: t channel, LHC_13TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: ATLAS: arXiv:2403.02126 (ATLAS, JHEP 05 (2024) 305), HEPData ins2764820 Results: sigma(tq), sigma(tbar q); correlation from R_t = 1.636 +0.036/-0.034; stat 0.4 %, 0.5 % (Table 3) | CMS: arXiv:1812.10514 (CMS, PLB 800 (2020) 135042): sigma(tq), sigma(tbar q); correlation from R_t = 1.68 +- 0.06 | experimental errors uncorrelated between the measurements (none published)
   SM (best): MCFM 10.1 NNLO, PDF4LHC21, m_t = 172.5 GeV (arXiv:2403.02126), one prediction for both experiments; theory rho(t, tbar) = 0.9363 from its R_t band 1.6623-1.6872 (its Fig. 8)
   Note: ATLAS: rho(t, tbar) = 0.9467 from the R_t error; CMS: rho(t, tbar) = 0.9743 from the R_t error
   HL-LHC 3000 fb^-1 projection: central = SM (best); rates and helicities: stat x
   sqrt(L/3000), syst / 2; normalized shapes: the covariance times f^2 L/3000 + (1 - f^2)/4,
   f^2 = the mean squared stat fraction; theory unchanged
   ============================================================ *)

RegisterObs["LHC_t_tch_13TeV_proj", <|
  "Label"        -> "LHC_t_tch_13TeV_proj",
  "Class"        -> "Top_LHC",
  "Subclass"     -> "single_top",
  "Subclasses"   -> {"single_top"},
  "NBins"        -> 4,
  "BinLabels"    -> {"ATLAS sigma(tq)", "ATLAS sigma(tbar q)", "CMS sigma(tq)", "CMS sigma(tbar q)"},
  "SMValue"      -> <|
    "LO"   -> {138.52037634538695, 83.12268073395107, 138.52037634538695, 83.12268073395107},
    "NLO"  -> {138.52037634538695, 83.12268073395107, 138.52037634538695, 83.12268073395107},
    "best" -> {134.2, 80., 134.2, 80.}
  |>,
  "Scale"        -> {172.5, 172.5, 172.5, 172.5},
  "BSMShift"     -> Lookup[BSMShiftTable, "LHC_t_tch_13TeV_proj", <|"LO" -> <|"Linear" -> ConstantArray[0, 4], "Quadratic" -> ConstantArray[0, 4]|>|>],
  "StatCorrMat"  -> {{1., 0.9467058223585159, 0., 0.}, {0.9467058223585159, 1., 0., 0.}, {0., 0., 1., 0.9743325094470907}, {0., 0., 0.9743325094470907, 1.}},
  "SystCorrMat"  -> {{0.9999999999999999, 0.9467354030067116, 0., 0.}, {0.9467354030067116, 1., 0., 0.}, {0., 0., 0.9999999999999999, 0.974789599251816}, {0., 0., 0.974789599251816, 1.}},
  "ThCorrMat"    -> {{1., 0.9363017997670718, 1., 0.9363017997670718}, {0.9363017997670718, 1., 0.9363017997670718, 1.}, {1., 0.9363017997670718, 1., 0.9363017997670718}, {0.9363017997670718, 1., 0.9363017997670718, 1.}},
  "Measurements" -> <|
    "LHC_13TeV" -> <|
      "Central" -> {134.2, 80., 134.2, 80.},
      "StatErr" -> {0.11838153009091691, 0.09073036977771004, 0.10939226054281292, 0.10939226054281292},
      "SystErr" -> {3.9906044654914123, 2.7419700946582184, 9.5, 6.},
      "ThErr"   -> {2.2, 1.6, 2.2, 1.6}
    |>
  |>
|>];
