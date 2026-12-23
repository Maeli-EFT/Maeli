(* ============================================================
   Observables/Future/ZandWpole_ee/Z_pole/Rmu.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   FCC-ee projection: the Asimov central is the default SM prediction;
   FCCee0 to FCCee2 carry the theory errors of the scenarios S0 to S2,
   FCCee3 none. The Legacy prescription of the current data does not apply.
   ------------------------------------------------------------
   SM value and Asimov centrals: Gamma_had/Gamma_mu of our closed-form SM
     source (the partial widths of arXiv:1906.08815, Dubovyk et al.) at the
     PDG 2025 input point, 20.7314. PDG 2025 Table 10.3 lists 20.747 (e, mu)
     and 20.794 (tau). These agree with the lepton-averaged ratio
     Gamma_had/<Gamma_l> (20.7472) and with that ratio times
     Gamma_e/Gamma_tau (20.7942); Maeli uses the ratios to the individual
     widths, as LEP measured them.
   FCC-ee projection: measurement errors from the FCC note for the 2026
     European Strategy (DOI 10.17181/n2emg-43f06), Table 5; theory errors from
     arXiv:2609.18607.
   ============================================================ *)

RegisterObs["Rmu", <|"Label" -> "Rmu", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {20.7314}, "NLO" -> {20.7314}, "best" -> {20.7314}|>, "Scale" -> {91.1876}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"FCCee3" -> <|"Central" -> {20.7314}, "StatErr" -> {4.98*^-5}, "SystErr" -> {4.77*^-5}|>, "FCCee2" -> <|"Central" -> {20.7314}, "StatErr" -> {4.98*^-5}, "SystErr" -> {4.77*^-5}, "ThErr" -> {0.0002}|>, "FCCee1" -> <|"Central" -> {20.7314}, "StatErr" -> {4.98*^-5}, "SystErr" -> {4.77*^-5}, "ThErr" -> {4.50*^-4}|>, "FCCee0" -> <|"Central" -> {20.7314}, "StatErr" -> {4.98*^-5}, "SystErr" -> {4.77*^-5}, "ThErr" -> {1.27*^-3}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "Rmu", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>]|>];
