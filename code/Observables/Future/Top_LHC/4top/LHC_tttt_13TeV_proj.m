(* ============================================================
   Observables/Future/Top_LHC/4top/LHC_tttt_13TeV_proj.m
   The inclusive four-top cross section, 13 TeV.
   HL-LHC 3 ab^-1 projection of the two Current bins.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
     bin 1, CMS HL-LHC: arXiv:2606.30862 (CMS-TOP-24-008), Sect. 3.6, Eq. (1), L = 138. fb^-1
        18.9 +3.7/-3.5 (stat) +2.5/-2.1 (syst) fb, symmetrized 3.6, 2.3
     bin 2, ATLAS HL-LHC: arXiv:2303.15061 (EPJC 83 (2023) 496; erratum EPJC 84 (2024) 156: cross section unchanged), L = 140. fb^-1
        22.5 +4.7/-4.3 (stat) +4.6/-3.4 (syst) fb, symmetrized 4.5, 4.
     HL-LHC 3000 fb^-1: central = SM; stat x sqrt(L/3000), syst / 2, theory unchanged
   SM: 13.4 fb, theory error 1.4 fb (mean of +1.0/-1.8), NLO(QCD+EW) + NLL',
     arXiv:2212.03259v1 Eq. (21) (13.37 +1.04/-1.78 fb); one prediction for
     both bins: ThCorrMat = all ones. SMValue LO = NLO = our LO SM rate.
   SMEFT: BSMtheory/ (our own tree-level calculation, raw LO shift).
   ============================================================ *)

RegisterObs["LHC_tttt_13TeV_proj", <|
  "Label"        -> "LHC_tttt_13TeV_proj",
  "Class"        -> "Top_LHC",
  "Subclass"     -> "4top",
  "Subclasses"   -> {"4top"},
  "NBins"        -> 2,
  "BinLabels"    -> {"CMS HL-LHC", "ATLAS HL-LHC"},
  "SMValue"      -> <|
    "LO"   -> {6.5933513723777, 6.5933513723777},
    "NLO"  -> {6.5933513723777, 6.5933513723777},
    "best" -> {13.4, 13.4}
  |>,
  "Scale"        -> {345., 345.},
  "BSMShift"     -> Lookup[BSMShiftTable, "LHC_tttt_13TeV_proj", <|"LO" -> <|"Linear" -> ConstantArray[0, 2], "Quadratic" -> ConstantArray[0, 2]|>|>],
  "StatCorrMat"  -> {{1., 0.}, {0., 1.}},
  "SystCorrMat"  -> {{1., 0.}, {0., 1.}},
  "ThCorrMat"    -> {{1., 1.}, {1., 1.}},
  "Measurements" -> <|
    "LHC_13TeV" -> <|
      "Central" -> {13.4, 13.4},
      "StatErr" -> {0.7721139812229798, 0.972111104761179},
      "SystErr" -> {1.15, 2.},
      "ThErr"   -> {1.4, 1.4}
    |>
  |>
|>];
