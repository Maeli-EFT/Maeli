(* ============================================================
   Observables/Future/Top_LHC/single_top/ATLAS_t_tch_13TeV_absy_t_norm_proj.m
   Single top: t channel, ATLAS_13TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: arXiv:2601.04938 (ATLAS, JHEP 05 (2026) 174), HEPData ins3098996: normalized parton-level |y(t)|, normalized to the total sigma(t q); total covariance; the last bin [1.45, 2.5] dropped, as in ATLAS's own chi^2
   SM (best): MCFM NNLO (HEPData column)
   Note: statistical errors used only for the HL-LHC projection, through f^2 = the mean of (stat/total)^2 over the four bins; the whole covariance is scaled, no statistical correlation matrix is formed
   HL-LHC 3000 fb^-1 projection: central = SM (best); rates and helicities: stat x
   sqrt(L/3000), syst / 2; normalized shapes: the covariance times f^2 L/3000 + (1 - f^2)/4,
   f^2 = the mean squared stat fraction; theory unchanged
   ============================================================ *)

RegisterObs["ATLAS_t_tch_13TeV_absy_t_norm_proj", <|
  "Label"        -> "ATLAS_t_tch_13TeV_absy_t_norm_proj",
  "Class"        -> "Top_LHC",
  "Subclass"     -> "single_top",
  "Subclasses"   -> {"single_top"},
  "NBins"        -> 4,
  "BinLabels"    -> {"|y| in [0, 0.25]", "|y| in [0.25, 0.6]", "|y| in [0.6, 1]", "|y| in [1, 1.45]"},
  "SMValue"      -> <|
    "LO"   -> {0.53119, 0.51357, 0.47387, 0.40598},
    "NLO"  -> {0.53119, 0.51357, 0.47387, 0.40598},
    "best" -> {0.53119, 0.51357, 0.47387, 0.40598}
  |>,
  "Scale"        -> {172.5, 172.5, 172.5, 172.5},
  "BSMShift"     -> Lookup[BSMShiftTable, "ATLAS_t_tch_13TeV_absy_t_norm_proj", <|"LO" -> <|"Linear" -> ConstantArray[0, 4], "Quadratic" -> ConstantArray[0, 4]|>|>],
  "CorrMat"      -> {{1., -0.41686697382475574, 0.5504365026740353, 0.6845982122675885}, {-0.41686697382475574, 1., -0.1892024425329723, -0.5054222811028746}, {0.5504365026740353, -0.1892024425329723, 1., 0.586956126094421}, {0.6845982122675885, -0.5054222811028746, 0.586956126094421, 0.9999999999999999}},
  "ThCorrMat"    -> {{1., 0., 0., 0.}, {0., 1., 0., 0.}, {0., 0., 1., 0.}, {0., 0., 0., 1.}},
  "Measurements" -> <|
    "ATLAS_13TeV" -> <|
      "Central" -> {0.53119, 0.51357, 0.47387, 0.40598},
      "ExpErr"  -> {0.012262744836826572, 0.010308529007414526, 0.007751499702391957, 0.010833847373629928},
      "ThErr"   -> {0.010658, 0.00080765, 0.00010134, 0.00074992}
    |>
  |>
|>];
