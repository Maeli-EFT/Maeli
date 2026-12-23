(* ============================================================
   Datasets/Future/Top_LHC/tt.m
   Singleton blocks for the CMS TOP-20-001 t tbar observables: absolute
   m_tt, normalized |y_tt| and cos(theta star).
   HL-LHC 3 ab^-1 projection (Asimov).
   The three blocks come from the same events and are treated as
   uncorrelated (HEPData has no covariance between tables); the rate
   enters through m_tt only.
   ------------------------------------------------------------
   Reference: arXiv:2108.02803 (CMS-TOP-20-001)
     DOI: 10.1103/PhysRevD.104.092013, Phys. Rev. D 104 (2021) 092013
     HEPData: ins1901295 v1, DOI 10.17182/hepdata.102956.v1
     Differential t tbar production cross sections (lepton + jets), parton level, 13 TeV
     HL-LHC 3 ab^-1 Asimov projection of the above (13 TeV theory)
   ------------------------------------------------------------
   Generated file (do not edit by hand).
   ============================================================ *)
If[!ValueQ[DatasetSingletons], DatasetSingletons = {}];
If[!ValueQ[DatasetGroups],     DatasetGroups     = {}];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Future",
  "Class"       -> "Top_LHC",
  "Subclass"    -> "tt",
  "Subclasses"  -> {"tt"},
  "Name"        -> "CMS_tt_14TeV_3000ifb_Mtt",
  "Observables" -> {"CMS_tt_14TeV_3000ifb_Mtt"},
  "Experiment"  -> "CMS_14TeV_3000ifb"
|>];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Future",
  "Class"       -> "Top_LHC",
  "Subclass"    -> "tt",
  "Subclasses"  -> {"tt"},
  "Name"        -> "CMS_tt_14TeV_3000ifb_Ytt_shape",
  "Observables" -> {"CMS_tt_14TeV_3000ifb_Ytt_shape"},
  "Experiment"  -> "CMS_14TeV_3000ifb"
|>];

AppendTo[DatasetSingletons, <|
  "Era"         -> "Future",
  "Class"       -> "Top_LHC",
  "Subclass"    -> "tt",
  "Subclasses"  -> {"tt"},
  "Name"        -> "CMS_tt_14TeV_3000ifb_cosTheta_shape",
  "Observables" -> {"CMS_tt_14TeV_3000ifb_cosTheta_shape"},
  "Experiment"  -> "CMS_14TeV_3000ifb"
|>];

