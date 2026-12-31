# Maeli — a Mathematica EFT Likelihood

Maeli builds **symbolic $\chi^2$ likelihoods** for global fits of the Standard
Model Effective Field Theory (SMEFT). The result is a polynomial in the
dimension-six Wilson coefficients (Warsaw basis, $\Lambda = 1$ TeV), ready to
minimize, profile or scan directly in Mathematica.

## What is included

| Class | Data |
|---|---|
| `ZandWpole_ee` | Z- and W-pole observables: LEP/SLD, and FCC-ee projections with four theory-uncertainty scenarios |
| `Higgs_LHC` | ATLAS and CMS Run-2 Higgs signal strengths (production $\times$ decay), di-Higgs; HL-LHC projections |
| `Top_LHC` | CMS $t\bar t$ (absolute $m_{t\bar t}$; normalized $\vert y_{t\bar t}\vert$ and $\cos\theta^*$), ATLAS and CMS four-top, CMS $t\bar t b\bar b$, single top ($t$ and $s$ channel, $tW$, $W$ helicity fractions; 5.02–13.6 TeV); HL-LHC projections |
| `AbovePole_ee` | LEP2: $e^+e^- \to f\bar f$ (cross sections, asymmetries, angular distributions, Bhabha, heavy flavor), $W$ pairs and $W$ branching fractions. FCC-ee projections: $e^+e^- \to f\bar f$ in bins of $\cos\theta$ at 163–365 GeV, $W$ pairs at 240–365 GeV, $W$ branching fractions, $e^+e^- \to ZH$ at 240 and 365 GeV ($\sigma(ZH)$ and $\sigma(ZH) \times \mathrm{Br}$ of ten Higgs decays, at tree level and one loop), and the scan of the $t\bar t$ threshold as a measurement of $(m_t, \alpha_s)$ |

The SM input parameters $m_Z$, $m_t$, $m_H$, $\alpha_s$ and $\alpha(m_Z^2)$ can be
fitted together with the Wilson coefficients (`"ParametricSM"`), with
ready-made or user-defined priors. Maeli also gives bounds on one
coefficient at a time and $\Delta\chi^2$ regions in a plane, runs the
coefficients to a high scale at one or two loops, and imposes exact flavor
symmetries such as $U(3)^5$ or $U(2)^5$. For a fit of many coefficients it
gives the marginalized bounds and the combinations that the data constrain;
a likelihood can be written in the parameters of a model, with the limit on
its mass; the SM inputs can be profiled in functions and planes; and
coefficients can be converted from the WCxf convention and between the Warsaw
and the Mainz basis.

[docs/DataSources.md](docs/DataSources.md) lists the source of every number,
dataset by dataset, and says where a number is our own calculation or choice.
The physics notes, [docs/PhysicsNotes.pdf](docs/PhysicsNotes.pdf), describe
how the predictions and the experimental inputs of the pole observables, the
$e^+e^-$ blocks above the Z pole, the top and the Higgs blocks are obtained,
their uncertainties and the checks made.

## Requirements

- Wolfram Mathematica 12.1 or later. Maeli is developed and tested with version
  15.0 on macOS; it has not been tested on Windows or Linux, and neither has
  its installer.
- Nothing else: the renormalization-group running of the Wilson coefficients
  to a high scale, at one and two loops, is included (`MaeliEvolve`; see the
  user guide). It was built using the two-loop beta functions of
  [arXiv:2601.19974](https://arxiv.org/abs/2601.19974).
- Optional: with LaTeX (`pdflatex`) and Ghostscript (`gs`) installed, the axis
  labels of plots are set by LaTeX. Without LaTeX Mathematica sets them. Without
  Ghostscript Mathematica 12.1 also sets them itself, and later versions show a
  formula of your own as an image. On Windows the
  folder `bin` of Ghostscript has to be on the `PATH`. The numbers in plots are
  in the font CMU Serif when it is installed, otherwise in Times. To install
  it, open the two `.otf` files in Maeli's folder `fonts` and restart
  Mathematica.

## Installation

**Automatic.** Evaluate this in a Mathematica notebook:

```mathematica
Import["https://raw.githubusercontent.com/Maeli-EFT/Maeli/main/install.wl"]
```

It downloads the current release (about 90 MB), checks every file, puts Maeli
into your Wolfram Applications folder, tests it in a separate kernel and says
which of the optional programs are missing. If a
copy is installed there already, it asks before replacing it, and keeps the
old one beside it as `Maeli.previous`. If there is a
`Maeli.previous` from an earlier update, Maeli's own files in it are deleted;
anything else in it (a notebook you saved there, a symbolic link and what it
points to) is kept, and the installer prints where.
Keep your own notebooks outside the
folder of Maeli. Then load Maeli in a fresh
kernel with the command the installer prints: ``<< Maeli` ``, or a `Get` with
the full path when another Maeli on `$Path` would be found first.

**Updates.** `MaeliCheckForUpdate[]` says whether a newer release exists and
what is new in it, and installs it if you agree (restart the kernel
afterwards). Maeli does not use the internet when it loads.

**In a script,** or for another folder, set the options of the installer
before the `Import`. A script cannot ask, so replacing an installed copy needs
`"Overwrite" -> True`:

```mathematica
MaeliInstaller`$Options = {"Overwrite" -> True, "Directory" -> "/path/to/Maeli"};
```

**By hand.**

1. On the repository's GitHub page, click Code $\to$ Download ZIP, and unzip it.
2. Rename the folder from `Maeli-main` to `Maeli`.
3. Move it into your Wolfram Applications folder. This opens that folder:

```mathematica
SystemOpen[FileNameJoin[{$UserBaseDirectory, "Applications"}]]
```

To update, replace the folder with a new download. With git, you can instead
clone the repository into that folder and update it with `git pull`; the
installer never changes a git clone.

You can also keep Maeli in any other folder and load it with its full path,
`Get["/path/to/Maeli/Maeli.m"]`. Maeli then registers its help when
it loads, so its help works in that session too.

## Quick start

```mathematica
Get["Maeli/Maeli.m"];      (* loads all data *)

(* LEP + SLD Z/W-pole data *)
lik = BuildLikelihood["LEP", GetObservables["Current", "ZandWpole_ee"]];
lik["Chi2"] /. Thread[lik["Variables"] -> 0]     (* chi^2 at the SM: 20.1230 *)

(* FCC-ee Z/W pole + HL-LHC top and Higgs projections *)
likF = BuildLikelihood["future",
         GetObservables["Future", {"ZandWpole_ee", "Top_LHC", "Higgs_LHC"}]];
```

**Running a script.** A Maeli ERROR usually aborts the run where it occurs, and
the process still exits with code 0: search the output for `ERROR` (see
*Tests* for how to run a script). Labels of observables in results print there
as their typesetting boxes; `ObservableLabel[label, "Text"]` gives the plain
text.

The data are organized as era $\to$ class $\to$ subclass $\to$ block $\to$ observable,
and `GetObservables` selects at any of these levels. The user guide,
[docs/UserGuide.md](docs/UserGuide.md) (also as a
[PDF](docs/UserGuide.pdf)), covers selecting data, the
`BuildLikelihood` options, pulls, combining likelihoods, priors, fast
evaluation, bounds and planes, the SM input parameters, RGE running, flavor
symmetries and how to add your own data.

**In Mathematica,** the Documentation Center has a guide, four tutorials and
reference pages for the functions: select a function name in a notebook and
choose Find Selected Function in the Help menu (F1 on Windows and Linux).
`RegisterObs`, for data of your own, is described in the user guide instead.

**For AI assistants:** [skills/maeli/SKILL.md](skills/maeli/SKILL.md), with
[reference.md](skills/maeli/reference.md), tells an LLM-based assistant how to
use Maeli correctly: the conventions, the data, worked recipes and the errors
met most often. It is in the Agent Skills format: an assistant that supports
skills can load the folder, and any other can read the file.

## Tests

Run a test file from the Maeli folder, with `wolframscript` or with the
kernel itself (on macOS `WolframKernel` is not on the `PATH`):

```bash
cd /path/to/Maeli
wolframscript -file tests/regression.wl
/Applications/Wolfram.app/Contents/MacOS/WolframKernel -script tests/regression.wl
```

The twelve files in `tests/`:

| File | Checks |
|---|---|
| `regression.wl` | reference $\chi^2$ values of many likelihoods |
| `test_getobservables.wl` | the data selector `GetObservables` |
| `test_loadclasses.wl` | loading part of the data; priors on the SM inputs |
| `test_flavor.wl` | flavor symmetries |
| `test_scoping.wl` | symbols of yours never take the place of Maeli's internal variables |
| `test_guards.wl` | inputs that must stop with an ERROR |
| `test_basis.wl` | the change of basis Warsaw $\leftrightarrow$ Mainz |
| `test_labels.wl` | the labels of the observables |
| `test_help.wl` | the registration of the help pages when Maeli loads |
| `test_hessian.wl` | `HessianMarginalize` and priors on combinations |
| `test_sminputs.wl` | the SM inputs integrated out (`"SMInputPriors"`) |
| `test_wcxf.wl` | `FromWCxf` and `ToWCxf`: coefficient values in the WCxf convention |

Each prints PASS/FAIL per check and exits with code 1 on any failure; a file
takes from seconds to a few minutes. Checks that do not apply to this release
are reported as skipped.

## Reporting problems

Please report a bug, a wrong number or an unclear passage of the
documentation as an issue at
[github.com/Maeli-EFT/Maeli/issues](https://github.com/Maeli-EFT/Maeli/issues),
with the Maeli version (`$MaeliVersion`), the Mathematica version, the
operating system and the lines that show the problem.

## New in 0.6.0

**Data and priors**

- The ATLAS Higgs signal strengths are those of the published combination,
  arXiv:2608.07332, instead of the earlier conference note. With the default
  options, the bounds from today's Higgs data on one coefficient at a time
  change by -13% to +6%. Some intervals now exclude zero slightly, mainly
  because ATLAS measures lower rates for Higgs production with a top-quark pair.
- The prior on the electromagnetic coupling at the Z mass in
  `SMInputPriorsFCCee` is now 0.00001 (relative) instead of 0.00003.

**New**

- The option `"SMInputPriors"` of `BuildLikelihood` integrates the SM input
  parameters out. Every bound, table and plane then includes their uncertainty.
- The physics notes have a chapter on the observables at the Z and W poles.
- The option `"Logo"` of `DeltaChi2Plot` puts the Maeli logo in a corner.
- Mathematica uses at most `$MaeliThreads` threads in Maeli, 4 by default. More
  gave no gain, and could slow Maeli down a lot on a busy computer.
- Figures of models whose high scale depends on a mass are drawn three to four
  times faster.

**Changed**

- `SingleOperatorBounds` gives `None`, no longer `Missing["NoBound"]`, as the
  observable at an end at infinity.
- `DeltaChi2` and `DeltaChi2Plot` with the option `"Region" -> "Global"`, which
  is not the default, could give a wrong minimum, or none, in planes with a
  direction that the data hardly constrain. The default was not affected.

A likelihood saved with an earlier version keeps the data it was built with.
Build it again to use the new data.

## New in 0.5.5

- Plots without Ghostscript: a formula of your own is now shown complete.
  Until now signs such as `\sum`, `\sqrt` and large brackets were missing
  without a message.
- A typed special character in a formula, such as "×", is no longer left out.
- The numbers and the legend of plots are in Times, no longer in a font without
  serifs, when the font CMU Serif is not installed. The font comes with Maeli, in
  the folder `fonts`. The legend follows the option `LabelStyle`.
- The installer says which of the optional programs, LaTeX and Ghostscript, and
  whether the font CMU Serif are missing.
- The help pages show where the examples of the options are, and no longer
  contain elements that Mathematica 12.1 does not know.
- The test `test_help` no longer fails when Maeli is installed in the
  Applications folder.

The data and the results are those of version 0.5.4.

## New in 0.5.4

With Ghostscript installed, LaTeX sets the labels of plots in Mathematica 12.1
too, and wide accents, as in the label of `CHWtilde`, are no longer left out in
any version. The data and the results are those of version 0.5.3.

## New in 0.5.3

The option tables of the help pages no longer show pink boxes in versions of
Mathematica before 13.2. The data and the results are those of version 0.5.2.

## New in 0.5.2

The help pages no longer show a red error box in versions of Mathematica before
14.3. The data and the results are those of version 0.5.1.

## New in 0.5.1

Maeli works with Mathematica 12.1 and later. The changes concern the installer,
the help pages and the typeset labels of plots; the data and the results are
those of version 0.5.0.

## New in 0.5.0

The first public release.

## Use of AI

This work was assisted by artificial intelligence in the form of the large
language models Claude (Anthropic) and GPT (OpenAI). The author remains fully
responsible for all results.

## Citation

If you use Maeli, please cite

> B. A. Stefanek, *Maeli: a Mathematica EFT likelihood*, in preparation.

## License

Copyright (C) 2026 Ben A. Stefanek.

**Code and data.** Maeli is free software: you can redistribute it and/or
modify it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or (at your
option) any later version. It is distributed in the hope that it will be
useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See [LICENSE](LICENSE)
for the full text. This covers every file outside `docs/` and
`Documentation/` (this README and `CITATION.cff` included), except `LICENSE`
itself, the text of the license, the fonts in `fonts/` and the logo,
`code/MaeliLogo.m` (see below).

**Additional term (section 7(b) of the GNU General Public License,
version 3).** The author attributions and the citation notices of Maeli (in
its source files, in this file and in `CITATION.cff`, and any notice printed
when the package is loaded) must be preserved in copies and in modified
versions.

**Your own notebooks and programs.** Notebooks, scripts and programs of your
own that only load Maeli and use its functions are not covered by this
license; you may publish them under any terms (an additional permission under
section 7 of the GNU General Public License, version 3).

**Numbers from other publications.** Maeli contains measurements, projections
and predictions published by others (cross sections, uncertainties,
correlations, coefficients of theory predictions). They stay under the terms
of their sources, which [docs/DataSources.md](docs/DataSources.md) lists; the
licenses above do not change those terms.

**Documentation.** The files in `docs/` (the User Guide, the physics notes
and the list of data sources) and the native documentation in
`Documentation/` are licensed under the Creative Commons
Attribution 4.0 International license
([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).

**Fonts.** The font files in `fonts/` are CMU Serif from the Computer Modern
Unicode fonts of Andrey V. Panov, unchanged. They are under the SIL Open Font
License 1.1, whose text is in `fonts/OFL.txt`.

**Logo.** The Maeli name and logo (including `code/MaeliLogo.m`) are not
covered by these licenses. They may be shown unchanged with unmodified copies
of Maeli and to refer to Maeli; all other rights are reserved.

Results obtained with Maeli (likelihoods, numbers, figures) are yours: the
license puts no condition on them. We ask that you cite Maeli as described
above.
