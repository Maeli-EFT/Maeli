(* ============================================================
   Observables/Future/Top_LHC/single_top/CMS_t_tch_13TeV_absy_norm_proj.m
   Single top: t channel, CMS_13TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: arXiv:1907.08330 (CMS, EPJC 80 (2020) 370), HEPData ins1744604 Tables 27, 28: normalized parton-level |y| of t + tbar, normalized to the sum of the five bins; the last bin is dropped
   SM (best): our LO shape (t + tbar); error 0.0272 of each bin = the largest LO -> NNLO change of the ATLAS t + tbar shape
   Note: statistical errors used only for the HL-LHC projection, through f^2 = the mean of (stat/total)^2 over the four bins; the whole covariance is scaled, no statistical correlation matrix is formed
   HL-LHC 3000 fb^-1 projection: central = SM (best); rates and helicities: stat x
   sqrt(L/3000), syst / 2; normalized shapes: the covariance times f^2 L/3000 + (1 - f^2)/4,
   f^2 = the mean squared stat fraction; theory unchanged
   ============================================================ *)

RegisterObs["CMS_t_tch_13TeV_absy_norm_proj", <|
  "Label"        -> "CMS_t_tch_13TeV_absy_norm_proj",
  "Class"        -> "Top_LHC",
  "Subclass"     -> "single_top",
  "Subclasses"   -> {"single_top"},
  "NBins"        -> 4,
  "BinLabels"    -> {"|y| in [0, 0.2]", "|y| in [0.2, 0.5]", "|y| in [0.5, 0.8]", "|y| in [0.8, 1.3]"},
  "SMValue"      -> <|
    "LO"   -> {0.5700551685245808, 0.557981691328046, 0.5275311305722875, 0.4609391972195785},
    "NLO"  -> {0.5700551685245808, 0.557981691328046, 0.5275311305722875, 0.4609391972195785},
    "best" -> {0.5700551685245808, 0.557981691328046, 0.5275311305722875, 0.4609391972195785}
  |>,
  "Scale"        -> {172.5, 172.5, 172.5, 172.5},
  "BSMShift"     -> Lookup[BSMShiftTable, "CMS_t_tch_13TeV_absy_norm_proj", <|"LO" -> <|"Linear" -> ConstantArray[0, 4], "Quadratic" -> ConstantArray[0, 4]|>|>],
  "CorrMat"      -> {{1., 0.3136927121187176, -0.6231917597012409, -0.5712234770696366}, {0.3136927121187176, 1., -0.46101684764922113, -0.5268553816155387}, {-0.6231917597012409, -0.46101684764922113, 1.0000000000000002, 0.6093894474974338}, {-0.5712234770696366, -0.5268553816155387, 0.6093894474974338, 1.}},
  "ThCorrMat"    -> {{1., 0., 0., 0.}, {0., 1., 0., 0.}, {0., 0., 1., 0.}, {0., 0., 0., 1.}},
  "Measurements" -> <|
    "CMS_13TeV" -> <|
      "Central" -> {0.5700551685245808, 0.557981691328046, 0.5275311305722875, 0.4609391972195785},
      "ExpErr"  -> {0.034976500719710535, 0.016952250702265144, 0.021424467595268667, 0.02017721418215697},
      "ThErr"   -> {0.015518267977209727, 0.015189598990596584, 0.014360661743896065, 0.012547869712622221}
    |>
  |>
|>];
