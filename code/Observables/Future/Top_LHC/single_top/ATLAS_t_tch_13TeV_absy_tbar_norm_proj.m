(* ============================================================
   Observables/Future/Top_LHC/single_top/ATLAS_t_tch_13TeV_absy_tbar_norm_proj.m
   Single top: t channel, ATLAS_13TeV.
   Generated file -- do not edit by hand.
   ------------------------------------------------------------
   Reference: arXiv:2601.04938 (ATLAS, JHEP 05 (2026) 174), HEPData ins3098996: normalized parton-level |y(tbar)|, normalized to the total sigma(tbar q); total covariance; the last bin [1.45, 2.5] dropped, as in ATLAS's own chi^2
   SM (best): MCFM NNLO (HEPData column)
   Note: statistical errors used only for the HL-LHC projection, through f^2 = the mean of (stat/total)^2 over the four bins; the whole covariance is scaled, no statistical correlation matrix is formed
   HL-LHC 3000 fb^-1 projection: central = SM (best); rates and helicities: stat x
   sqrt(L/3000), syst / 2; normalized shapes: the covariance times f^2 L/3000 + (1 - f^2)/4,
   f^2 = the mean squared stat fraction; theory unchanged
   ============================================================ *)

RegisterObs["ATLAS_t_tch_13TeV_absy_tbar_norm_proj", <|
  "Label"        -> "ATLAS_t_tch_13TeV_absy_tbar_norm_proj",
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
  "BSMShift"     -> Lookup[BSMShiftTable, "ATLAS_t_tch_13TeV_absy_tbar_norm_proj", <|"LO" -> <|"Linear" -> ConstantArray[0, 4], "Quadratic" -> ConstantArray[0, 4]|>|>],
  "CorrMat"      -> {{1., 0.10978513728626811, -0.5777630168349746, -0.2324311191543405}, {0.10978513728626811, 1., -0.3524966872197797, -0.3681268695567103}, {-0.5777630168349746, -0.3524966872197797, 1., 0.53053690595349}, {-0.2324311191543405, -0.3681268695567103, 0.53053690595349, 1.0000000000000002}},
  "ThCorrMat"    -> {{1., 0., 0., 0.}, {0., 1., 0., 0.}, {0., 0., 1., 0.}, {0., 0., 0., 1.}},
  "Measurements" -> <|
    "ATLAS_13TeV" -> <|
      "Central" -> {0.58593, 0.56567, 0.50646, 0.41405},
      "ExpErr"  -> {0.018793595091812797, 0.010554401620708467, 0.015976205305388833, 0.00980339202005941},
      "ThErr"   -> {0.00065609, 0.0018183, 0.00044945, 0.0002646}
    |>
  |>
|>];
