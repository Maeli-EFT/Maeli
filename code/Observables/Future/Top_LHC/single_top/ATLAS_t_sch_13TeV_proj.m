(* ============================================================
   Observables/Future/Top_LHC/single_top/ATLAS_t_sch_13TeV_proj.m
   Single top: s channel, ATLAS_13TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: arXiv:2610.11465 (ATLAS, preprint CERN-EP-2026-265): sigma(t bbar + tbar b) = 10.8 +- 1.5 (stat) +- 1.6 (syst) pb
   SM (best): NNLO QCD (Liu, Gao, arXiv:1807.03835), m_t = 172.5 GeV
   HL-LHC 3000 fb^-1 projection: central = SM (best); rates and helicities: stat x
   sqrt(L/3000), syst / 2; normalized shapes: the covariance times f^2 L/3000 + (1 - f^2)/4,
   f^2 = the mean squared stat fraction; theory unchanged
   ============================================================ *)

RegisterObs["ATLAS_t_sch_13TeV_proj", <|
  "Label"        -> "ATLAS_t_sch_13TeV_proj",
  "Class"        -> "Top_LHC",
  "Subclass"     -> "single_top",
  "Subclasses"   -> {"single_top"},
  "NBins"        -> 1,
  "BinLabels"    -> {"sigma(tb + tbar b)"},
  "SMValue"      -> <|
    "LO"   -> {7.735616078876394},
    "NLO"  -> {7.735616078876394},
    "best" -> {11.07}
  |>,
  "Scale"        -> {172.5},
  "BSMShift"     -> Lookup[BSMShiftTable, "ATLAS_t_sch_13TeV_proj", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>],
  "StatCorrMat"  -> {{1.}},
  "SystCorrMat"  -> {{1.}},
  "ThCorrMat"    -> {{1.}},
  "Measurements" -> <|
    "ATLAS_13TeV" -> <|
      "Central" -> {11.07},
      "StatErr" -> {0.324037034920393},
      "SystErr" -> {0.8},
      "ThErr"   -> {0.185}
    |>
  |>
|>];
