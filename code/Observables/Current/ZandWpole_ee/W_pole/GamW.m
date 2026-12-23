(* ============================================================
   Observables/Current/ZandWpole_ee/W_pole/GamW.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs are dimensionless (Lambda = 1 TeV implicit).
   ------------------------------------------------------------
   Reference (data): 2.085 +- 0.042 GeV is the PDG 2024 W listing ("OUR
     FIT"), NOT PDG 2025, whose average is 2.14 +- 0.05 GeV (scale factor
     1.7; it adds ATLAS 2024, 2.202 +- 0.047). Maeli's W-pair calculations
     take 80.361 / 2.085 GeV (measured mass and width) as kinematic inputs;
     the Higgs calculations use the W mass of the alpha scheme (79.965 GeV
     at tree level), and the h -> W W* fold of the FCC-ee Z H block the
     width 2.085 GeV. The measurement key "LEP" is kept for
     compatibility; it does not name the experiments.
   Reference (SM value): PDG 2025 (rpp2025-rev-standard-model), Sec. 10,
     Eq. (10.69).
   Theory error 1 MeV: our allowance for the approximations of the width
     formula. It is not the 1 MeV that PDG 2025 gives after Eq. (10.69),
     which is mostly the parametric error from alpha_s. With "ParametricSM"
     it overlaps partly with the alpha_s response (0.37 MeV for today's error
     on alpha_s); without it the 42 MeV total error would change by 0.03%.
   ============================================================ *)


RegisterObs["GamW", <|"Label" -> "GamW", "Class" -> "ZandWpole_ee", "Subclass" -> "W_pole",
 "Subclasses" -> {"W_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {2.090}, "NLO" -> {2.090}, "best" -> {2.090}|>,
 "Scale" -> {91.1876}, "CorrMat" -> {{1.}}, "ThCorrMat" -> {{1.}},
 "Measurements" -> <|"LEP" -> <|"Central" -> {2.085}, "ExpErr" -> {0.042}, "ThErr" -> {0.001}|>|>,
 "BSMShift" -> Lookup[BSMShiftTable, "GamW", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>]|>];