(* ============================================================
   Observables/Future/ZandWpole_ee/Z_pole/AtauFB.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   FCC-ee projection: the Asimov central is the default SM prediction;
   FCCee0 to FCCee2 carry the theory errors of the scenarios S0 to S2,
   FCCee3 none. The Legacy prescription of the current data does not apply.
   ------------------------------------------------------------
   FCC-ee projection: measurement errors from the FCC note for the 2026
     European Strategy (DOI 10.17181/n2emg-43f06), Table 5; theory errors from
     arXiv:2609.18607.
   ============================================================ *)

RegisterObs["AtauFB", <|"Label" -> "AtauFB", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {0.01618}, "NLO" -> {0.01618}, "best" -> {0.01618}|>, "Scale" -> {91.1876}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"FCCee3" -> <|"Central" -> {0.01618}, "StatErr" -> {2.8*^-6}, "SystErr" -> {2.4*^-6}|>, "FCCee2" -> <|"Central" -> {0.01618}, "StatErr" -> {2.8*^-6}, "SystErr" -> {2.4*^-6}, "ThErr" -> {1.04*^-6}|>, "FCCee1" -> <|"Central" -> {0.01618}, "StatErr" -> {2.8*^-6}, "SystErr" -> {2.4*^-6}, "ThErr" -> {4.30*^-5}|>, "FCCee0" -> <|"Central" -> {0.01618}, "StatErr" -> {2.8*^-6}, "SystErr" -> {2.4*^-6}, "ThErr" -> {4.46*^-5}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "AtauFB", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>]|>];
