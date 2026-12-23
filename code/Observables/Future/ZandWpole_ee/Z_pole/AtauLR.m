(* ============================================================
   Observables/Future/ZandWpole_ee/Z_pole/AtauLR.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   FCC-ee projection: the Asimov central is the default SM prediction;
   FCCee0 to FCCee2 carry the theory errors of the scenarios S0 to S2,
   FCCee3 none. The Legacy prescription of the current data does not apply.
   ------------------------------------------------------------
   FCC-ee projection: measurement errors from the FCC note for the 2026
     European Strategy (DOI 10.17181/n2emg-43f06), Table 5; theory errors from
     arXiv:2609.18607.
   A_tau from tau polarization alone (Table 5 row "from tau polarisation"):
     the "combined" row also holds the A_FB information already in the fit.
   ============================================================ *)

RegisterObs["AtauLR", <|"Label" -> "AtauLR", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {0.1469}, "NLO" -> {0.1469}, "best" -> {0.1469}|>, "Scale" -> {91.1876}, "CorrMat" -> {{1.}}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"FCCee3" -> <|"Central" -> {0.1469}, "StatErr" -> {5.*^-6}, "SystErr" -> {2.*^-4}|>, "FCCee2" -> <|"Central" -> {0.1469}, "StatErr" -> {5.*^-6}, "SystErr" -> {2.*^-4}, "ThErr" -> {4.72*^-6}|>, "FCCee1" -> <|"Central" -> {0.1469}, "StatErr" -> {5.*^-6}, "SystErr" -> {2.*^-4}, "ThErr" -> {4.03*^-5}|>, "FCCee0" -> <|"Central" -> {0.1469}, "StatErr" -> {5.*^-6}, "SystErr" -> {2.*^-4}, "ThErr" -> {6.81*^-5}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "AtauLR", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>]|>];
