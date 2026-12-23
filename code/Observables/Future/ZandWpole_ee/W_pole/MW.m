(* ============================================================
   Observables/Future/ZandWpole_ee/W_pole/MW.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs are dimensionless (Lambda = 1 TeV implicit).
   ------------------------------------------------------------
   FCC-ee projection: measurement errors (absolute) from the FCC Feasibility
     Study Report, arXiv:2505.00272v1, Table 2 (the same in Tables 4 and 6 of
     the FCC note for the 2026 European Strategy, DOI 10.17181/n2emg-43f06);
     theory errors from arXiv:2609.18607.
     S0: 1.0 MeV SM prediction (Table 5) (+) 0.6 MeV threshold cross
     section (Table 8) = 1.17 MeV. The 0.3 MeV of Table 2 (in S1) estimates
     the same extraction error, so it is not added.
   ============================================================ *)

RegisterObs["MW", <|"Label" -> "MW", "Class" -> "ZandWpole_ee", "Subclass" -> "W_pole", 
 "Subclasses" -> {"W_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {80.356}, "NLO" -> {80.356}, "best" -> {80.356}|>, 
 "Scale" -> {91.1876}, "ThCorrMat" -> {{1.}}, 
 "Measurements" -> <|"FCCee3" -> <|"Central" -> {80.356}, 
     "StatErr" -> {1.8*^-4}, "SystErr" -> {1.6*^-4}|>, "FCCee2" -> <|"Central" -> {80.356}, 
     "StatErr" -> {1.8*^-4}, "SystErr" -> {1.6*^-4}, "ThErr" -> {0.0001}|>, 
   "FCCee1" -> <|"Central" -> {80.356}, "StatErr" -> {1.8*^-4}, "SystErr" -> {1.6*^-4}, 
     "ThErr" -> {3.16*^-4}|>, "FCCee0" -> <|"Central" -> {80.356}, "StatErr" -> {1.8*^-4}, "SystErr" -> {1.6*^-4}, 
     "ThErr" -> {1.17*^-3}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "MW", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>]|>];