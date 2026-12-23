(* ============================================================
   Observables/Future/ZandWpole_ee/Z_pole/SigmaZ.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   FCC-ee projection: the Asimov central is the default SM prediction;
   FCCee0 to FCCee2 carry the theory errors of the scenarios S0 to S2,
   FCCee3 none. The Legacy prescription of the current data does not apply.
   ------------------------------------------------------------
   FCC-ee projection: measurement errors (absolute) from the FCC Feasibility
     Study Report, arXiv:2505.00272v1, Table 2 (the same in Tables 4 and 6 of
     the FCC note for the 2026 European Strategy, DOI 10.17181/n2emg-43f06);
     theory errors from arXiv:2609.18607.
   ============================================================ *)

RegisterObs["SigmaZ", <|"Label" -> "SigmaZ", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {41.492}, "NLO" -> {41.492}, "best" -> {41.492}|>, "Scale" -> {91.1876}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"FCCee3" -> <|"Central" -> {41.492}, "StatErr" -> {3.*^-5}, "SystErr" -> {8.*^-4}|>, "FCCee2" -> <|"Central" -> {41.492}, "StatErr" -> {3.*^-5}, "SystErr" -> {8.*^-4}, "ThErr" -> {0.0003}|>, "FCCee1" -> <|"Central" -> {41.492}, "StatErr" -> {3.*^-5}, "SystErr" -> {8.*^-4}, "ThErr" -> {1.73*^-3}|>, "FCCee0" -> <|"Central" -> {41.492}, "StatErr" -> {3.*^-5}, "SystErr" -> {8.*^-4}, "ThErr" -> {2.33*^-3}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "SigmaZ", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>]|>];
