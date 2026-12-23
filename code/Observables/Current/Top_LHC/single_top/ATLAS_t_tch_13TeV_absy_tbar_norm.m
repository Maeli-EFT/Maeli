(* ============================================================
   Observables/Current/Top_LHC/single_top/ATLAS_t_tch_13TeV_absy_tbar_norm.m
   Single top: t channel, ATLAS_13TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: arXiv:2601.04938 (ATLAS, JHEP 05 (2026) 174), HEPData ins3098996: normalized parton-level |y(tbar)|, normalized to the total sigma(tbar q); total covariance; the last bin [1.45, 2.5] dropped, as in ATLAS's own chi^2
   SM (best): MCFM NNLO (HEPData column)
   Note: statistical errors used only for the HL-LHC projection, through f^2 = the mean of (stat/total)^2 over the four bins; the whole covariance is scaled, no statistical correlation matrix is formed
   ============================================================ *)

RegisterObs["ATLAS_t_tch_13TeV_absy_tbar_norm", <|
  "Label"        -> "ATLAS_t_tch_13TeV_absy_tbar_norm",
  "Class"        -> "Top_LHC",
  "Subclass"     -> "single_top",
  "Subclasses"   -> {"single_top"},
  "NBins"        -> 4,
  "BinLabels"    -> {"|y| in [0, 0.25]", "|y| in [0.25, 0.6]", "|y| in [0.6, 1]", "|y| in [1, 1.45]"},
  "SMValue"      -> <|
    "LO"   -> {0.58593, 0.56567, 0.50646, 0.41405},
    "NLO"  -> {0.58593, 0.56567, 0.50646, 0.41405},
    "best" -> {0.58593, 0.56567, 0.50646, 0.41405}
  |>,
  "Scale"        -> {172.5, 172.5, 172.5, 172.5},
  "BSMShift"     -> Lookup[BSMShiftTable, "ATLAS_t_tch_13TeV_absy_tbar_norm", <|"LO" -> <|"Linear" -> ConstantArray[0, 4], "Quadratic" -> ConstantArray[0, 4]|>|>],
  "CorrMat"      -> {{1., 0.10978513728626811, -0.5777630168349746, -0.2324311191543405}, {0.10978513728626811, 1., -0.3524966872197797, -0.3681268695567103}, {-0.5777630168349746, -0.3524966872197797, 1., 0.53053690595349}, {-0.2324311191543405, -0.3681268695567103, 0.53053690595349, 1.0000000000000002}},
  "ThCorrMat"    -> {{1., 0., 0., 0.}, {0., 1., 0., 0.}, {0., 0., 1., 0.}, {0., 0., 0., 1.}},
  "Measurements" -> <|
    "ATLAS_13TeV" -> <|
      "Central" -> {0.59239, 0.53815, 0.50599, 0.40978},
      "ExpErr"  -> {0.040809312662675415, 0.02291833327273168, 0.03469149751740331, 0.02128755504984074},
      "ThErr"   -> {0.00065609, 0.0018183, 0.00044945, 0.0002646}
    |>
  |>
|>];
