![NeuroAnalyzer.jl](images/neuroanalyzer.png#gh-light-mode-only)
![NeuroAnalyzer.jl](images/neuroanalyzer-dark.png#gh-dark-mode-only)

[![DOI: 10.5281/zenodo.7372648](images/doi.png)](https://doi.org/10.5281/zenodo.7372648) [![status-badge](https://ci.codeberg.org/api/badges/AdamWysokinski/NeuroAnalyzer.jl/status.svg)](https://ci.codeberg.org/AdamWysokinski/NeuroAnalyzer.jl) [![docs-badge](https://img.shields.io/badge/documentation-blue.svg)](https://neuroanalyzer.org/docs/) [![tuts-badge](https://img.shields.io/badge/tutorials-blue.svg)](https://neuroanalyzer.org#tutorials) [![license-badge](https://img.shields.io/badge/licence-BSD_2C-blue.svg)](https://codeberg.org/AdamWysokinski/NeuroAnalyzer.jl/src/branch/main/LICENSE) [![JOSS-status](https://joss.theoj.org/papers/cefb2c86708619ddd786b49ce47c98df/status.svg)](https://joss.theoj.org/papers/cefb2c86708619ddd786b49ce47c98df)

NeuroAnalyzer.jl is a high-performance [Julia](https://julialang.org) toolbox for exploring, visualizing, and analyzing neurophysiological data - including EEG, MEG, ECoG, SEEG, iEEG, NIRS, MEP, and EDA recordings.

The toolbox provides both high-level and low-level functions, along with interactive GUI components for exploratory work. Individual functions can be chained into reproducible analysis pipelines - Julia scripts that capture every step of your workflow. Combined with Julia's computational performance and native support for distributed computing, this makes NeuroAnalyzer especially well-suited for processing large neurophysiological datasets across computing clusters.

Three additional components extend the core functionality:

1. **NeuroStimulation** - modeling of non-invasive brain stimulation protocols (TES/TMS) (_in development_)
2. **NeuroTester** - designing and running psychological experiments (_in development_)
3. **NeuroRecorder** - recording neurophysiological signals directly within Julia (_in development_)

NeuroAnalyzer is a free, non-commercial, collaborative project built for researchers in neuroscience, neurology, and psychiatry.

NeuroAnalyzer website is located at [https://neuroanalyzer.org](https://neuroanalyzer.org).

Note: this toolbox is under active development and its API is subject to changes.

## Installation

A single command installs (or updates) Julia and NeuroAnalyzer.

Linux and macOS:

```sh
curl -fsSL https://neuroanalyzer.org/install.sh | sh
```

Windows (PowerShell):

```powershell
irm https://neuroanalyzer.org/install.ps1 | iex
```

### From Julia

Install NeuroAnalyzer from the project repository on Codeberg, as shown below.

> **Do not use `Pkg.add("NeuroAnalyzer")`.** The version in the Julia General registry (0.26.9) is old and will not be updated: the registration service of the registry supports only GitHub and GitLab, while NeuroAnalyzer is developed on Codeberg (the repositories on GitHub and GitLab are only [mirrors](#mirrors)). New versions are released only in the Codeberg repository. If you have installed NeuroAnalyzer from the registry, run the command below to switch to the current version.

The stable branch is `main` and is installed by default:

```julia
using Pkg
Pkg.add(url = "https://codeberg.org/AdamWysokinski/NeuroAnalyzer.jl")
```

The development branch, `devel`, contains the newest features and fixes, but may be less stable:

```julia
using Pkg
Pkg.add(url = "https://codeberg.org/AdamWysokinski/NeuroAnalyzer.jl",
        rev = "devel")
```

### Mirrors

If Codeberg is not available, NeuroAnalyzer can be installed from one of its mirrors. They are updated automatically after each change in the Codeberg repository and have the same branches and releases:

- GitHub: [JuliaHealth/NeuroAnalyzer.jl](https://github.com/JuliaHealth/NeuroAnalyzer.jl)
- GitLab: [AdamWysokinski/NeuroAnalyzer.jl](https://gitlab.com/AdamWysokinski/NeuroAnalyzer.jl)

For example, from GitLab:

```julia
using Pkg
Pkg.add(url = "https://gitlab.com/AdamWysokinski/NeuroAnalyzer.jl")
```

Later updates will also come from the mirror. To switch back to Codeberg, run the installation command above again. The installation scripts (`install.sh`, `install.ps1`) try the mirrors automatically.

### Fixed version for a study

The version number shows what to expect from an update: a new minor version (e.g. 0.27 → 0.28) may break scripts or change results, a patch version (e.g. 0.27.0 → 0.27.1) does not. The [changelog](https://neuroanalyzer.org/changelog.html) lists both kinds of changes.

The old name of a renamed function works, with a warning, until the next minor version, unless this could give wrong results (see [deprecated functions](https://neuroanalyzer.org/tutorials/neuroanalyzer_download.html#deprecated-functions)).

To keep the same version throughout a study, install a release by its number in the folder of the study:

```julia
using Pkg
Pkg.activate("my_study")
Pkg.add(url = "https://codeberg.org/AdamWysokinski/NeuroAnalyzer.jl",
        rev = "0.28.0")
```

`Pkg.update()` then updates the other packages, but not NeuroAnalyzer. To keep the versions of all packages, do not run it and keep the `Project.toml` and `Manifest.toml` files of the folder.

This works for release 0.26.12 and newer; older releases may fail to install, because their resource files were not kept on the server.

## Quickstart

Start NeuroAnalyzer:

```julia
using NeuroAnalyzer
```

## Documentation

Complete [API reference](https://neuroanalyzer.org/docs) is available.

Changelog and commit details are available at [https://neuroanalyzer.org/changelog.html](https://neuroanalyzer.org/changelog.html).

## Tutorials

NeuroAnalyzer tutorials are available at [https://neuroanalyzer.org#tutorials](https://neuroanalyzer.org#tutorials).

## Requirements

See [Requirements](https://neuroanalyzer.org/requirements.html) for more details.

## What's next

This [roadmap](https://neuroanalyzer.org/roadmap.html) gives an overview of where NeuroAnalyzer is headed. It is not exhaustive, and the order of items does not reflect implementation priority.

You are encouraged to add new functions required for your study. You may also submit a feature request using Codeberg [NeuroAnalyzer.jl](https://codeberg.org/AdamWysokinski/NeuroAnalyzer.jl) repository page.

## License

This software is licensed under [The 2-Clause BSD License](LICENSE).

### Third-party files

- [`src/internal/eventcodes.txt`](src/internal/eventcodes.txt): table of GDF event codes from the [BioSig project](https://biosig.sourceforge.net/) (BioSig 3.9.5; Copyright (C) 2004-2015 Alois Schlögl), which is part of the GDF specification. It is not covered by the BSD license. BioSig licenses it under the GNU General Public License v3 or later, or alternatively allows its use in any application without the GPL restrictions provided that the table is not modified, changed, converted or transformed. NeuroAnalyzer uses it under the alternative license and distributes it unmodified; it is only read at load time to decode GDF event types. See the file header for the full license terms. Suggestions for changes to the table should be addressed to its author, not to NeuroAnalyzer.
- [`locs/standard_1005_2D.tsv`](locs/standard_1005_2D.tsv), [`locs/standard_1005_3D.tsv`](locs/standard_1005_3D.tsv), [`locs/standard_1010_2D.tsv`](locs/standard_1010_2D.tsv), [`locs/standard_1010_3D.tsv`](locs/standard_1010_3D.tsv), [`locs/standard_1020_2D.tsv`](locs/standard_1020_2D.tsv), [`locs/standard_1020_3D.tsv`](locs/standard_1020_3D.tsv): standard 10-05, 10-10 and 10-20 electrode positions from [eeg_positions](https://github.com/sappelhoff/eeg_positions) ([doi:10.5281/zenodo.3718568](https://doi.org/10.5281/zenodo.3718568); Copyright 2018 eeg_positions developers). They are not covered by the BSD license, but distributed under the MIT license. NeuroAnalyzer distributes them unmodified (tables from `data/Nz-T10-Iz-T9` of that repository). See [`locs/LICENSE-eeg_positions.txt`](locs/LICENSE-eeg_positions.txt) for the full license terms.

## Financial support

If you would like to support the project financially, we have the Liberapay account:
<a href="https://liberapay.com/~1829183/donate"><img alt="Donate using Liberapay" src="https://liberapay.com/assets/widgets/donate.svg"></a>

## How to Cite

If NeuroAnalyzer contributed to your research, please cite the [JOSS article →](https://doi.org/10.21105/joss.07734):

```{bibtex}
@article{Wysokiński_2025,
    doi = {10.21105/joss.07734},
    url = {https://doi.org/10.21105/joss.07734},
    year = {2025},
    publisher = {The Open Journal},
    volume = {10},
    number = {107},
    pages = {7734},
    author = {Adam Wysokiński},
    title = {NeuroAnalyzer: Julia toolbox for analyzing neurophysiological data},
    journal = {Journal of Open Source Software}
}
```

## Contributing

Every contribution (bug reports, fixes, new ideas, feature requests or additions, speed optimization, better code, documentation improvements, typos, etc.) to the project is highly welcomed.

Bugs, suggestions and questions should be reported using the Codeberg [AdamWysokinski/NeuroAnalyzer.jl](https://codeberg.org/AdamWysokinski/NeuroAnalyzer.jl/issues) (preferred method) or GitHub [JuliaHealth/NeuroAnalyzer.jl](https://github.com/JuliaHealth/NeuroAnalyzer.jl/issues) issues page.

See [CONTRIBUTING.md](CONTRIBUTING.md) for how to report issues, open pull requests and run the tests.

## Contributors

Below is the list of contributors and their affiliations.

[Adam Wysokiński](mailto:adam.wysokinski@neuroanalyzer.org) [![ORCID](images/orcid.png)](https://orcid.org/0000-0002-6159-6579)

[![Medical University of Lodz](images/umed.png)](https://en.umed.pl)
