(* ============================================================
   Observables/Current/ZandWpole_ee/W_pole/MW.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs are dimensionless (Lambda = 1 TeV implicit).
   ------------------------------------------------------------
   Reference (data): 80.361 +- 0.008 GeV is the PRELIMINARY combination of
     CMS, ATLAS, LHCb and D0 by G. Bozzi and M. Schott, arXiv:2506.01887v1,
     Sec. 3.3 and Table 3 ("80361 +- 8 MeV"). It contains no LEP and no CDF
     measurement; the PDF uncertainties are combined approximately; its ATLAS
     input is ATLAS-CONF-2023-004, 80360 +- 16 MeV, not the 2024 paper's
     80366.5 +- 15.9 MeV. It differs from the PDG 2025 value, 80.3692 +-
     0.0133 GeV (W listing, "OUR EVALUATION"; 80.369 +- 0.013 in the EW
     review, Eq. (10.32)), which is the 2023 combination without CDF, made
     before the CMS and ATLAS results of 2024. The measurement key "LEP" is
     kept for compatibility; it does not name the experiments.
   Reference (SM value): PDG 2025 (rpp2025-rev-standard-model), Sec. 10.
   Theory error 4 MeV: the missing higher orders, hep-ph/0311148 and PDG
     2025 Eq. (10.70).
   ============================================================ *)

RegisterObs["MW", <|"Label" -> "MW", "Class" -> "ZandWpole_ee", "Subclass" -> "W_pole", 
 "Subclasses" -> {"W_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {80.356}, "NLO" -> {80.356}, "best" -> {80.356}|>, 
 "Scale" -> {91.1876}, "CorrMat" -> {{1.}}, "ThCorrMat" -> {{1.}}, 
 "Measurements" -> <|"LEP" -> <|"Central" -> {80.361}, "ExpErr" -> {0.008}, 
     "ThErr" -> {0.004}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "MW", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>]|>];