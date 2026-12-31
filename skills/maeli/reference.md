# Maeli: functions and frequent errors

A short map of the public functions (details in `docs/UserGuide.md`, at the root of the Maeli
repository), and the errors met most often with their cause. The functions check their option names and values:
a misspelled option name stops with an ERROR that names the closest valid one, a value that is not allowed with
an ERROR that lists the allowed ones. `MaeliEvolve`, `MaeliEvolveMatrix`, `MaeliChangeBasis` and
`MaeliBasisMatrix` do not stop: they give a Mathematica message and return `$Failed`. (`MaeliSMCoupling` has no options;
at a number outside the range of the data it gives a message and `Indeterminate`.) All coefficients are those of DsixTools' symmetric flavor basis, not the
WCxf basis (`SKILL.md`, Conventions).

## Functions

| Function | What it does |
|---|---|
| `GetObservables[era, class, subclass, block, observable, opts]` | select blocks; each level a String, a list or `All`; options `EWPOTheory` (Future data), `Collider` (`"FCCee"`, the default), `"Experiment"`; a list of blocks even when one block is named, with the theory filter in effect |
| `MaeliCheckForUpdate[]` | is there a newer release? Asks before installing in a notebook; `"Install" -> True` or `False` decides beforehand; `<\|"Loaded", "Latest", "Updated"\|>`, or `$Failed` without a connection |
| `PrintObservables[...]`, `PrintObservables[lik]`, `PrintDatasetSummary[]` | print a selection; the observables of a likelihood as a tree; the census of the data |
| `BuildLikelihood[name, blocks, opts]` | the likelihood: `lik["Chi2"]`, `["Variables"]`, `["PullTable"]`, `["Observables"]` (class -> subclass -> block -> observables, the era first when both eras are in it), `["Options"]`; stored for the functions, not listed by `Keys`: `["Arrays"]`, `["PullArrays"]`, `["Dataset"]`; `"EFTtruncation"` `"Linear"` (default) or `"Quadratic"`; `"HiScale"` (GeV) runs the coefficients from there; `"Model" -> {coefficient -> expression, ...}` makes it a function of a model's parameters |
| `MergeLikelihoods[{lik1, lik2}]` | sum of $\chi^2$; refuses a block present twice |
| `AddPriors[lik, {c -> sigma, c2 -> {mu, sigma}}]` | Gaussian priors on coefficients or SM input shifts, also on a linear combination, e.g. `SMP["dmt"] - 0.01736 SMP["dalphas"] -> 0.00145` (the potential-subtracted top mass; not for a symbolic high scale; on a `"Model"` likelihood not with a parameter of the model). A name that is not a variable, a Wilson coefficient (independent component), a flavor parameter or an SM input shift is an ERROR (a typo, `Cll[2,1,1,2]`); `"AllowAbsent" -> True` skips only this name check (the restrictions of `"Coefficients"`, a flavor symmetry or `"Model"` still apply) |
| `HessianMarginalize[lik, vars]` | bounds with all other listed variables marginalized, for a Gaussian likelihood (`"EFTtruncation" -> "Linear"`, `"ParametricSM"` `False` or `"Linear"`): `hm["Bounds"][c]` = `<\|"Marginalized", "Individual", "EffScale", "IndividualEffScale"\|>`; `"BestFit"`, `"Covariance"`, `"Correlation"`, `"Directions"` (the constrained combinations, strongest first), `"FlatDirections"` (infinite intervals), `"WeakDirections"` (`"WeakScale"`, 0.5 TeV); SM-input shifts marginalized only when listed; `BoundTable[hm]` (with a second table of the directions; `"Directions" -> False` leaves it out) |
| `Chi2Function[lik, vars, point, "Fixed" -> rules]` | $\chi^2$ at the point: one number for each listed variable, in that order (others 0). Without `point` a fast function `f` of the variables, called as `f[point]`, for many evaluations. `"Profile" -> "SMInputs"` (or a list of variables) minimizes over those variables at every point (they must enter linearly; priors on those the data leave free); the same option in `Chi2Gradient`, `DeltaChi2`, `DeltaChi2Plot`. `"Details" -> True` (`Chi2Function` only) gives `<\|"Chi2", "Profiled"\|>` |
| `Chi2Gradient`, `Chi2Hessian` | gradient and full Hessian, the same coordinates and point (`"Profile"`: `Chi2Gradient` only, not `Chi2Hessian`); `Chi2Hessian[lik, vars]` without a point is the matrix itself when the $\chi^2$ is quadratic in `vars` (the linear truncation), otherwise a function. With a point always a vector and a matrix ($2H^{-1}$ at a minimum: the local covariance of the listed variables, the others fixed at 0) |
| `Chi2Slice[lik, {c1, c2 -> expr}]` | the $\chi^2$ as a formula in a few variables or model parameters |
| `Chi2QuadraticForm[lik, vars]` | `"Constant"`, `"Linear"`, `"Matrix"`: $\chi^2 = c_0 + b\cdot v + v\cdot F\cdot v$ (ERROR if not quadratic) |
| `SingleOperatorBounds[lik or {liks}, coefficients]` | one-coefficient intervals, per likelihood `<\|coefficient -> <\|"Interval", "EffScale", "Observables", "Status" (only when not "ok")\|>\|>` (`"EffScale"` only for a Wilson coefficient, `"Observables"` only with `"ConstrainingObs" -> True`); `"Details" -> True`: the flat list of detailed rows, one per coefficient and likelihood, without `"Interval"` (`"Lower"`, `"Upper"`, `"EffScale"`, `"EffScaleLower"`, `"EffScaleUpper"`, `"Status"`, `"Intervals"`, `"Chi2Min"`, `"ObservableLower"`, `"ObservableUpper"`; labels with the bin, option `"Bins"`); options `"DeltaChi2"` (4), `"Region"` (`"SM"`: counted from the lowest minimum connected to the SM point; `"Global"`: from the global minimum on the line); a model's parameter without a default value (a mass): the lower limit, `"MassRange"` |
| `BoundTable[...]` | the same as a table, strongest first; a number with an asterisk is a bound that is not plain (`"Notes" -> True` names its status), `"Best" -> False` drops the columns of the best likelihood, `"SortBy"` orders the rows (a likelihood's name or position, `"Best"`, `None` = as given) |
| `DeltaChi2Plot[liks, {c1, a, b}, {c2, a, b}]` | regions in a plane (`"DeltaChi2"` 5.99; `"Region"` (`"SM"`: the level counted from the lowest $\chi^2$ connected to the SM point; `"Global"`); `"Model"` for model parameters; `"Minimum"`, `"MinimumRegion"`; `"Combine" -> True`; `"Profile"`, one for all or one entry per likelihood such as `{None, "SMInputs"}`); `"Logo" -> True` (or a corner, `{Left, Top}`, or `Scaled[{x, y}]`) adds the Maeli logo |
| `DeltaChi2[liks, {c1, a, b}, {c2, a, b}]` | the same without a figure: `"Chi2Min"`, `"Minimum"`, `"Chi2SM"`, the expression `"DeltaChi2"`, `"Region"`, `"OtherMinima"` (its option `"DeltaChi2"` only sets the region on the SM side: apply the threshold to the expression; a reference far out along a direction the data do not constrain can come with more digits than machine numbers, which `Chi2Function` does not reproduce) |
| `EvalPullTable[lik, point]`, `ConstrainingObs[lik, point]` | per-observable pulls at a point (each with its own covariance), largest change first; each row `<\|"Observable", "Bin", "Experiment", "Chi2", "Chi2Ref", "DeltaChi2", "DeltaPull", "Shift", "Name"\|>` ("Bin" only when the label names a bin: read rows by key, a position reads another field; "Name" = the observable's name, for a data row the key of `"Overrides"` (a prior's row: `"Experiment"` `"prior"`); "Shift" = the move of the prediction in units of the error), ranked by `"RankBy"` (`"DeltaChi2"` default, `"DeltaPull"`, `"Shift"`; the same option in the bound functions), unrounded (`"Digits" -> n` for a printout); `ConstrainingObs` gives `{label, experiment}` from the first row, not the row (under `"RankBy"`; its label with the bin ranked first inside it; `"Bins" -> Automatic`, `All`, `None`) |
| `BuildPullTable[lik, opts]` | makes the pull rows later, for a build with `"BuildPullTable" -> False` or with other `"Pulls"` (from the data installed now) |
| `ObservableLabel[obs]`, `ObservableLabel[obs, bin]`, `ObservableLabel[string]` | the label of an observable or of one bin, or of a name the functions above returned; second argument `"Display"` (default), `"Text"`, `"TeX"` |
| `ExportLikelihood[lik, file]`, `ImportLikelihood[file]` | save and load (`.wxf` binary, `.m` text) |
| `SMPrediction[obs]` | the SM value per bin that a build with the default options uses (options `"SMPredictions"`, `"PertOrder"`) |
| `BSMShift[obs, "PertOrder" -> "NLO"]` | the stored shift `<\|"Linear", "Quadratic"\|>`, one polynomial per bin; the LO shift where an observable has no NLO one |
| `MaeliEvolve[c, low, high]`, `MaeliEvolveMatrix`, `MaeliEvolveInfo[]` | Maeli's running on its own (scales in GeV, 10 GeV to $5\times10^{19}$ GeV) |
| `MaeliSMCoupling[name, mu]` | SM couplings on the running's trajectory: `"g"`, `"gp"`, `"gs"`, `"lambda"`, `"yt"`, `"yb"`, `"ytau"`, `"Gu"`, `"Gd"`, `"Ge"` |
| `MaeliChangeBasis[rules, mu]`, `MaeliChangeBasis["Mainz" or "Warsaw", mu]`, `MaeliBasisMatrix` | coefficients between the Warsaw basis and the Mainz basis of arXiv:2601.19974 at one scale: values to values, or a list of replacement rules |
| `FromWCxf[rules]`, `ToWCxf[rules]` | values of coefficients from the WCxf convention (wilson, flavio, smelli) to Maeli's symmetric one, divided by the multiplicity $m$ (2 for `Cll[1, 2, 2, 1]`, 4 for `Cee[1, 1, 2, 2]`, 1 for most), and back; Maeli's names on both sides; a list of rules, one rule or an Association; names that are not coefficients pass unchanged |
| `FlavorInvariants[sym]`, `FlavorRules[sym, coefficients]`, `ImposeFlavorSymmetry[lik, sym]` | exact flavor symmetries |
| `SMInputShifts`, `SMInputsPDG2025`, `SMInputPriorsPDG2025`, `SMInputPriorsFCCee` | the SM input shifts, the reference point, ready-made priors |
| `BuildLikelihood[..., "SMInputPriors" -> SMInputPriorsFCCee]` | the SM inputs integrated out with these priors: bounds, planes and models include their uncertainty, and the shifts are not variables. Every input the data depend on needs a prior. Merge only likelihoods with the same priors (data that do not depend on the inputs merge freely) |

`MaeliEvolve[c, low, high]` is the coefficient at the low scale as a combination of the coefficients at the
high scale:

```mathematica
row = MaeliEvolve[CHD, 91.1876, 3000., "Sources" -> {CHD, CHq3[3, 3]}];  (* C_HD at m_Z from 3 TeV *)
Coefficient[row, {CHD, CHq3[3, 3]}]  (* {0.759, -0.0350} *)
```

```mathematica
MaeliSMCoupling["yt", 3000.]  (* 0.810 *)
```

`MaeliChangeBasis` converts between Maeli's Warsaw coefficients and the Mainz basis in which
the two-loop anomalous dimensions of arXiv:2601.19974 are given (its Appendix A; tree level plus a one-loop part whose
only source is `MzCluqe`, the coefficient of the crossed scalar-current operator that replaces the Warsaw tensor). A Mainz coefficient is `Mz` in front of the Warsaw-style name; where the Mainz basis has a
pair, the crossed operator has the suffix `x`. Traps: `MzCHD` is twice `CHbox`, and `CHD` is `MzCHDx`; `CHW` is
$g^2$ times `MzCHW` (gauge couplings are factored out of the Mainz coefficients); the indices of `MzCluqe` are in the
order l, u, q, e.

```mathematica
{CHD, CHbox, CHW} /. MaeliChangeBasis[{MzCHDx -> 1., MzCHD -> 1., MzCHW -> 0.3}, 3000.]  (* {1., 0.5, 0.120} *)
```

- Values: `MaeliChangeBasis[{MzCHW -> 0.3, ...}, mu]` (Mainz to Warsaw) or with Warsaw names (Warsaw to Mainz). Values
  may be expressions and `mu` a symbol, so the result can be the `"Model"` of `BuildLikelihood` with `"HiScale" -> M`
  when its entries are real. A real Mainz value can give complex Warsaw values through the CKM phase (`MzCHD` feeds
  `CuH[1, 3]`), and `"Model"` refuses complex rules: then evaluate the replacement rules below at the model point,
  every other Mainz coefficient zero (`MaeliChangeBasis["Mainz", M] /. point /. Thread[Keys[MaeliChangeBasis["Warsaw",
  M]] -> 0]`, the zero rules dropped; the keys of the opposite list are exactly the Mainz coefficients, so a model
  parameter named `Mz...` is kept). In that recipe write every coefficient of `point` once, with the indices of an
  independent component: `Complement[Keys[point], Keys[MaeliChangeBasis["Warsaw", M]]]` must be `{}`. A dependent name
  (`MzCqqx[3, 3, 1, 1]` for `MzCqqx[1, 1, 3, 3]`) matches no rule and is lost without a message; the values form takes
  both names.
  Entries that are exactly zero are left out: read a result with `Lookup[rules, coefficient, 0]`.
- Replacement rules: `expr /. MaeliChangeBasis["Mainz", mu]` writes a Warsaw expression (e.g. `lik["Chi2"]`) in Mainz
  symbols; `"Warsaw"` is the other direction. With a scale the symbols are real coordinates and each rule is the real
  part of the map (a small imaginary remainder from the CKM phase is dropped).
- The scale decides how the SM couplings appear: a number gives numbers, a symbol `MaeliSMCoupling[..., M]`, no scale
  the symbols `g`, `gp`, `gs`, `\[Lambda]`, `Gu[i, j]`, ... and the exact complex map.
- The rules hold at one scale: the `"HiScale"` of a likelihood with running. Maeli itself works in Warsaw
  coefficients throughout: there is no running, bound or plane in Mainz coordinates.
- For a one-loop matching result $C_0 + C_1/(16\pi^2)$ in the Mainz basis convert $C_0$ with the default and $C_1$
  with `"MapOrder" -> 0`, then add the first and $1/(16\pi^2)$ times the second, key by key.

## Frequent errors

| Symptom | Cause | What to do |
|---|---|---|
| The script ends early, exit code 0, later results missing | a Maeli ERROR aborts the script where it occurs | search the output for `ERROR`; print a last line and check it is there |
| A result is `$Failed` or an unevaluated call, and the script went on | some failures print a Wolfram message (`Name::tag`) or an `ERROR` line without aborting, e.g. `MaeliEvolve` with a wrong option value | check every result's value and shape, and the output for messages |
| The $\chi^2$ of a block changes when its observables are named | naming observables (fifth argument of `GetObservables`) drops their correlations, with a WARNING | select the block (fourth argument) and leave the observables at `All` |
| A limit off by orders of magnitude | units: the coefficients are in $\mathrm{TeV}^{-2}$, the running's scales in GeV | check one number by hand |
| `ERROR: ... not variables of this likelihood: X (did you mean ...)`, or `X (a Wilson coefficient that this likelihood does not depend on)` | a typo, a coefficient these data do not depend on, or a symbol of another context | compare with `lik["Variables"]`; `"AllowAbsent" -> True` ignores absent ones |
| A function of the running (`MaeliEvolve`, ...) stays unevaluated, `::shdw` messages | its name was read before Maeli was loaded (e.g. the whole script in one expression) | load Maeli in a statement of its own at the top of the script |
| An override removes the SMEFT dependence of an observable, or changes the $\chi^2$ with a zero extra shift | `"Overrides"` replaces the whole shift and is not truncated: Maeli's shift was left out, or its quadratic part added to a linear build (or left out of a quadratic one) | add the parts of Maeli's shift your truncation keeps: `e = BSMShift[obs, "PertOrder" -> order]; e["Linear"] + ...` (linear default), `e["Linear"] + e["Quadratic"] + ...` with `"Quadratic"`; `order` the build's `"PertOrder"` (`"NLO"` by default) |
| "All coefficients = 1" gives a huge $\chi^2$ with `"ParametricSM"` | the SM input shifts are variables too | use `Complement[lik["Variables"], SMInputShifts]` |
| `lik["Chi2"]` is `Missing["NotBuilt"]` | its estimated size exceeds a million terms (2 MB with a symbolic scale or a `"Model"`), or `"SymbolicChi2" -> False` | use the accessors, or `"SymbolicChi2" -> True` (with a symbolic scale only if the functions of the scale fit in `$ScaleArrayMaxBytes`) |
| Maeli is slow while many kernels run on one computer | the kernels compete for the cores; building, fitting and plotting use up to `$MaeliThreads` threads (by default 4, or half the number of cores if that is less), `MaeliEvolve` and the other functions of the running, called directly, as many as Mathematica is set to | `$MaeliThreads = 1` in each kernel |
| `ERROR: BuildLikelihood -- ... observable(s) are selected under more than one future scenario` | two Future scenarios joined | one scenario per likelihood |
| `MergeLikelihoods: ERROR -- block name(s) appear in more than one input` | the same data in two of the likelihoods | build one likelihood from the joined blocks, each once |
| `ERROR: ... LHC blocks of both eras in one likelihood` | Current and Future blocks of an LHC class together: the HL-LHC projection contains the Run 2 data | one era of LHC data per likelihood, merge and `"Combine"`; compare the eras side by side |
| `ERROR -- the same measurement (observable, experiment) is in more than one input` | a block together with an observable isolated from it | select the block once, whole |
| `ERROR: ... have a value in this session` | a coefficient, an SM-input shift or a variable of the likelihood was assigned (`CHD = 0.1`) | `Clear` the symbol; give values through `"Fixed"`, a point or `/.` |
| `EvalPullTable` or `ConstrainingObs` stops on a name in the point | a name that is not a variable of the likelihood, a Wilson coefficient, a flavor parameter or an SM-input shift is an ERROR | correct the name; for symbols of your own that only some likelihoods have, `"AllowAbsent" -> True` |
| A model's limit does not change when a coefficient is added to the matching | with `"HiScale"`, a coefficient missing from the rules of `"Model"` (or from `"Coefficients"`) is zero at the high scale | give a rule for every coefficient the model generates |
| `ERROR: ... is a parameter of a model without a default value ... give its value in "Fixed"` | the rules cannot be evaluated with that parameter at 0 (a mass) | give it in `"Fixed"` or as a variable |
| `ERROR: ... the model does not decouple there` (a limit on a mass) | at the top of `"MassRange"` the $\chi^2$ is not that of the SM | raise the top of `"MassRange"`, check that every rule vanishes as the mass grows, or bound another parameter |
| `Inverse` of a Hessian fails or gives huge errors | directions the data do not constrain at this order | use `HessianMarginalize`, which finds the flat directions from the response and reports them; otherwise check `Eigenvalues` (state the cut); fit fewer, impose a symmetry, add data or priors. With `"Quadratic"`, a coefficient that enters only squared has zero curvature at zero on Asimov data at the SM (measured residuals give it a curvature of either sign) and is still bounded: `SingleOperatorBounds` |
| The angular ratios appear in S3 only | they have no theory-error estimate | compare scenarios with the subclasses `{"Z_pole", "W_pole"}` |
| A Future `AbovePole_ee` likelihood has many more coefficients than expected | the FCC-ee $ZH$ block (subclass `Higgs`) is part of the class: 228 coefficients at NLO, 60 without it, under the linear default (247 and 90 with `"Quadratic"`) | to leave it out, name the subclasses `{"difermion", "eeWW", "W_branching", "tt_threshold"}` |
| `"Status"` is `"disjoint"` or `"zero excluded"` | quadratic terms (`"EFTtruncation" -> "Quadratic"`) give more than one allowed interval, or the data prefer a non-zero value | read `"Intervals"` (with `"Details" -> True`); quote the region you mean (`"Region" -> "SM"` is the default) |
| `"Status"` is `"domain edge"` | a rule stops being a real number at that edge, e.g. $\sqrt{1-(1000/M)^2}$ at $M = 1000$, before the $\chi^2$ reaches the level | do not quote that edge as a limit from the data; it is the end of the range in which the model is defined |
| A bound differs from one counted from the global minimum | `"Region" -> "SM"` counts from the lowest minimum connected to the SM point | `"Region" -> "Global"`; say which was used |
| A model plane's region looks shifted or empty | its reference can be the SM point outside the plotted rectangle | read `DeltaChi2[...]["Minimum"]`; `"Minimum" -> "SM"` or a larger `"MinimumRegion"` |
| `MinValue` of a slice gives a wrong value | a known weakness on these polynomials | `FindMinimum`, or the lowest real stationary point via `NSolve` |
| `ERROR: ... the high scale of this likelihood is the symbol L` | the likelihood was built with a symbolic `"HiScale"` | give `L -> value` in `"Fixed"`, or `L` as a variable |
| `ImposeFlavorSymmetry` refuses a likelihood | it was built with a symbolic scale or with `"Coefficients"`, or it already carries a symmetry | give `"FlavorSymmetry"` to `BuildLikelihood`; impose another symmetry on the original likelihood |
| A model with only top-quark couplings has no effect on the pole data | at tree level the pole predictions depend on 23 coefficients (41 with `"Quadratic"`) | use `"PertOrder" -> "NLO"` (default) and running from the matching scale |
| External numbers differ by factors of 2 or 4 in four-fermion terms | flavor basis: symmetric (Maeli) against WCxf "independent" | a WCxf value: $C_{\rm sym} = C_{\rm ind}/m$, i.e. `FromWCxf[rules]`; a WCxf prediction slope: $\times m$ (`SKILL.md`, Conventions) |
| `ERROR: FromWCxf -- not components of the Wilson coefficients: Cll[2, 1, 1, 2] ...` | WCxf and Maeli name a coefficient by the same component of each set of equal ones | use the suggested name (`Cll[1, 2, 2, 1]`); a component that is the conjugate of the suggested one takes the conjugate value |
| A Future likelihood is not at $\chi^2 = 0$ at the SM point | a non-default SM baseline (`"SMPredictions"`, `"PertOrder"`) | `"AsimovCentrals" -> True` |
| Dipole, $C_W$ or $C_G$ terms with the wrong sign | covariant-derivative convention of the other code | Maeli uses $D = \partial + igA$ |
| New pull rows of a saved likelihood do not match its $\chi^2$ | an update changed the data since the file was saved | rebuild it with `BuildLikelihood` |
