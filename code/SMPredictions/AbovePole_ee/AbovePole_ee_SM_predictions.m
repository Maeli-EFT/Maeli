(* ============================================================
   code/SMPredictions/AbovePole_ee/AbovePole_ee_SM_predictions.m
   Generated file -- do not edit by hand.
   Parametric SM predictions for the AbovePole_ee class, in the fractional
   input shifts SMP["d..."] (see code/SMPredictions/ZandWpole_ee/). The bins of
   FCCee_tt_threshold are the inputs m_t^pole and alpha_s themselves, so the shifts
   are exactly linear.
   ============================================================ *)
If[!ValueQ[SMShiftTable], SMShiftTable = <||>];
AssociateTo[SMShiftTable, "FCCee_tt_threshold" -> <|
  "Linear"    -> {172.56*SMP["dmt"], 0.1177*SMP["dalphas"]},
  "Quadratic" -> {0, 0},
  "Exact"     -> {172.56*SMP["dmt"], 0.1177*SMP["dalphas"]}|>];
