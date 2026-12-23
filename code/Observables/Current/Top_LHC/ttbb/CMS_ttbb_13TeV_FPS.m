(* ============================================================
   Observables/Current/Top_LHC/ttbb/CMS_ttbb_13TeV_FPS.m
   sigma(t tbar + at least two additional b jets), CMS, full
   phase space (all top decays; additional b jets not from the top or W
   decays), 13 TeV.
   Four CMS measurements, one per bin.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
     bin 1, dilepton 2016: arXiv:2003.06467 (CMS-TOP-18-002), Table 4, full phase space, dilepton, L = 35.9 fb^-1
        data 2.9 +- 0.1 (stat) +- 0.5 (syst) pb; SM (MG5_aMC FxFx) 2.4 +- 0.4 pb;
        theory: cut set C (pT > 30 GeV, |eta| < 2.5, Delta R(b, b) > 0.4)
     bin 2, lepton+jets 2016: arXiv:2003.06467 (CMS-TOP-18-002), Table 4, full phase space, lepton+jets, L = 35.9 fb^-1
        data 4.7 +- 0.2 (stat) +- 0.6 (syst) pb; SM (MG5_aMC FxFx) 4.1 +- 0.4 pb;
        theory: cut set A (pT > 20 GeV, |eta| < 2.5, Delta R(b, b) > 0.4)
     bin 3, all-jet 2016: arXiv:1909.05306 (CMS-TOP-18-011), total phase space, all-jet, L = 35.9 fb^-1
        data 5.5 +- 0.3 (stat) +1.6/-1.3 (syst) pb; SM (MG5_aMC FxFx) 3.6 +- 0.3 pb;
        theory: cut set B (pT > 20 GeV, |eta| < 2.4, Delta R(b, b) > 0.4)
     bin 4, dilepton 2017: arXiv:2012.09225 (CMS-TOP-20-003), full phase space, dilepton, L = 41.5 fb^-1
        data 4.54 +- 0.35 (stat) +- 0.56 (syst) pb; SM (MG5_aMC FxFx) 3.39 +- 0.66 pb;
        theory: cut set B (pT > 20 GeV, |eta| < 2.4, Delta R(b, b) > 0.4)
   ------------------------------------------------------------
   Errors: Split Stat/Syst, uncorrelated between bins (none published),
   asymmetric errors symmetrized. Theory: ThErr = the uncertainty quoted
   with each prediction, taken as fully correlated between the bins.
   SMValue LO = NLO = best = the paper's prediction; the SMEFT shift in
   BSMtheory/ is that value times our LO ratios.
   ============================================================ *)

RegisterObs["CMS_ttbb_13TeV_FPS", <|
  "Label"        -> "CMS_ttbb_13TeV_FPS",
  "Class"        -> "Top_LHC",
  "Subclass"     -> "ttbb",
  "Subclasses"   -> {"ttbb"},
  "NBins"        -> 4,
  "BinLabels"    -> {"dilepton 2016", "lepton+jets 2016", "all-jet 2016", "dilepton 2017"},
  "SMValue"      -> <|
    "LO"   -> {2.4, 4.1, 3.6, 3.39},
    "NLO"  -> {2.4, 4.1, 3.6, 3.39},
    "best" -> {2.4, 4.1, 3.6, 3.39}
  |>,
  "Scale"        -> {345., 345., 345., 345.},
  "BSMShift"     -> Lookup[BSMShiftTable, "CMS_ttbb_13TeV_FPS", <|"LO" -> <|"Linear" -> ConstantArray[0, 4], "Quadratic" -> ConstantArray[0, 4]|>|>],
  "StatCorrMat"  -> {{1., 0., 0., 0.}, {0., 1., 0., 0.}, {0., 0., 1., 0.}, {0., 0., 0., 1.}},
  "SystCorrMat"  -> {{1., 0., 0., 0.}, {0., 1., 0., 0.}, {0., 0., 1., 0.}, {0., 0., 0., 1.}},
  "ThCorrMat"    -> {{1., 1., 1., 1.}, {1., 1., 1., 1.}, {1., 1., 1., 1.}, {1., 1., 1., 1.}},
  "Measurements" -> <|
    "CMS_13TeV" -> <|
      "Central" -> {2.9, 4.7, 5.5, 4.54},
      "StatErr" -> {0.1, 0.2, 0.3, 0.35},
      "SystErr" -> {0.5, 0.6, 1.45, 0.56},
      "ThErr"   -> {0.4, 0.4, 0.3, 0.66}
    |>
  |>
|>];
