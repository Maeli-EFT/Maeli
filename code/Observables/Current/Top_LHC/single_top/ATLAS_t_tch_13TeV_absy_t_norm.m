(* ============================================================
   Observables/Current/Top_LHC/single_top/ATLAS_t_tch_13TeV_absy_t_norm.m
   Single top: t channel, ATLAS_13TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: arXiv:2601.04938 (ATLAS, JHEP 05 (2026) 174), HEPData ins3098996: normalized parton-level |y(t)|, normalized to the total sigma(t q); total covariance; the last bin [1.45, 2.5] dropped, as in ATLAS's own chi^2
   SM (best): MCFM NNLO (HEPData column)
   Note: statistical errors used only for the HL-LHC projection, through f^2 = the mean of (stat/total)^2 over the four bins; the whole covariance is scaled, no statistical correlation matrix is formed
   ============================================================ *)

RegisterObs["ATLAS_t_tch_13TeV_absy_t_norm", <|
  "Label"        -> "ATLAS_t_tch_13TeV_absy_t_norm",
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
  "BSMShift"     -> Lookup[BSMShiftTable, "ATLAS_t_tch_13TeV_absy_t_norm", <|"LO" -> <|"Linear" -> ConstantArray[0, 4], "Quadratic" -> ConstantArray[0, 4]|>|>],
  "CorrMat"      -> {{1., -0.41686697382475574, 0.5504365026740353, 0.6845982122675885}, {-0.41686697382475574, 1., -0.1892024425329723, -0.5054222811028746}, {0.5504365026740353, -0.1892024425329723, 1., 0.586956126094421}, {0.6845982122675885, -0.5054222811028746, 0.586956126094421, 0.9999999999999999}},
  "ThCorrMat"    -> {{1., 0., 0., 0.}, {0., 1., 0., 0.}, {0., 0., 1., 0.}, {0., 0., 0., 1.}},
  "Measurements" -> <|
    "ATLAS_13TeV" -> <|
      "Central" -> {0.53413, 0.51904, 0.47462, 0.41434},
      "ExpErr"  -> {0.02641628285735902, 0.022206530570982944, 0.016698203496184852, 0.0233381661661751},
      "ThErr"   -> {0.010658, 0.00080765, 0.00010134, 0.00074992}
    |>
  |>
|>];
