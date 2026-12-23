(* ============================================================
   Observables/Future/ZandWpole_ee/Z_pole/GamZ.m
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

RegisterObs["GamZ", <|"Label" -> "GamZ", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {2.4942}, "NLO" -> {2.4942}, "best" -> {2.4942}|>, "Scale" -> {91.1876}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"FCCee3" -> <|"Central" -> {2.4942}, "StatErr" -> {4.*^-6}, "SystErr" -> {1.2*^-5}|>, "FCCee2" -> <|"Central" -> {2.4942}, "StatErr" -> {4.*^-6}, "SystErr" -> {1.2*^-5}, "ThErr" -> {0.000016}|>, "FCCee1" -> <|"Central" -> {2.4942}, "StatErr" -> {4.*^-6}, "SystErr" -> {1.2*^-5}, "ThErr" -> {3.76*^-5}|>, "FCCee0" -> <|"Central" -> {2.4942}, "StatErr" -> {4.*^-6}, "SystErr" -> {1.2*^-5}, "ThErr" -> {8.69*^-5}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "GamZ", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>]|>];
