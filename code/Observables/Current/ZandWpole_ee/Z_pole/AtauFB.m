(* ============================================================
   Observables/Current/ZandWpole_ee/Z_pole/AtauFB.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   PDG 2025 SM default + SMValueAlt (arXiv:2103.12074) Legacy
   overlay; intrinsic SM theory error as ThErr (ThErrAlt = 0 for Legacy).
   ------------------------------------------------------------
   Reference (data): the LEP lineshape combination as revised by P. Janot
     and S. Jadach, Phys. Lett. B 803 (2020) 135319, arXiv:1912.02067,
     Table B.13 (non-universal fit; the corrected Bhabha luminosity), with
     its correlation matrix (block Z1-LEP). The original combination is
     arXiv:hep-ex/0509008, Phys. Rept. 427 (2006) 257. m_Z, the ninth
     parameter of that fit, is not an observable here: the eight values
     and their matrix are the marginal over it.
   Reference (SM value): PDG 2025 (rpp2025-rev-standard-model).
   Theory error: the intrinsic (missing-higher-order) error of the SM
     prediction: the sin^2 theta_eff errors of arXiv:1906.08815, Table 8
     (4.3e-5 for leptons, 5.3e-5 for b quarks, used as a proxy for c and s),
     propagated to the asymmetry. The uncertainty in PDG's Table 10.3 is not
     used, since it contains the errors of the inputs.
   ============================================================ *)

RegisterObs["AtauFB", <|"Label" -> "AtauFB", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {0.01618}, "NLO" -> {0.01618}, "best" -> {0.01618}|>, "Scale" -> {91.1876}, "CorrMat" -> {{1.}}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"LEP" -> <|"Central" -> {0.0188}, "ExpErr" -> {0.0017}, "ThErr" -> {0.000075}, "ThErrAlt" -> {0.}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "AtauFB", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>], "SMValueAlt" -> <|"LO" -> {0.0162}, "NLO" -> {0.0162}, "best" -> {0.0162}|>|>];
