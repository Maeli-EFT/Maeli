(* ============================================================
   Observables/Current/Top_LHC/single_top/LHC_t_tch_13TeV.m
   Single top: t channel, LHC_13TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: ATLAS: arXiv:2403.02126 (ATLAS, JHEP 05 (2024) 305), HEPData ins2764820 Results: sigma(tq), sigma(tbar q); correlation from R_t = 1.636 +0.036/-0.034; stat 0.4 %, 0.5 % (Table 3) | CMS: arXiv:1812.10514 (CMS, PLB 800 (2020) 135042): sigma(tq), sigma(tbar q); correlation from R_t = 1.68 +- 0.06 | experimental errors uncorrelated between the measurements (none published)
   SM (best): MCFM 10.1 NNLO, PDF4LHC21, m_t = 172.5 GeV (arXiv:2403.02126), one prediction for both experiments; theory rho(t, tbar) = 0.9363 from its R_t band 1.6623-1.6872 (its Fig. 8)
   Note: ATLAS: rho(t, tbar) = 0.9467 from the R_t error; CMS: rho(t, tbar) = 0.9743 from the R_t error
   ============================================================ *)

RegisterObs["LHC_t_tch_13TeV", <|
  "Label"        -> "LHC_t_tch_13TeV",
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
  "BSMShift"     -> Lookup[BSMShiftTable, "LHC_t_tch_13TeV", <|"LO" -> <|"Linear" -> ConstantArray[0, 4], "Quadratic" -> ConstantArray[0, 4]|>|>],
  "CorrMat"      -> {{1., 0.9467058223585159, 0., 0.}, {0.9467058223585159, 1., 0., 0.}, {0., 0., 1., 0.9743325094470907}, {0., 0., 0.9743325094470907, 1.}},
  "ThCorrMat"    -> {{1., 0.9363017997670718, 1., 0.9363017997670718}, {0.9363017997670718, 1., 0.9363017997670718, 1.}, {1., 0.9363017997670718, 1., 0.9363017997670718}, {0.9363017997670718, 1., 0.9363017997670718, 1.}},
  "Measurements" -> <|
    "LHC_13TeV" -> <|
      "Central" -> {137., 84., 130., 77.},
      "ExpErr"  -> {8., 5.5, 19.026297590440446, 12.041594578792296},
      "ThErr"   -> {2.2, 1.6, 2.2, 1.6}
    |>
  |>
|>];
