# Contributing to NeuroAnalyzer

Every contribution (bug reports, fixes, new ideas, feature requests or additions, speed optimization, better code, documentation improvements, typos, etc.) to the project is highly welcomed.

Please follow the [Code of Conduct](CODE_OF_CONDUCT.md).

## Reporting issues

Bugs, suggestions and questions should be reported using the Codeberg [AdamWysokinski/NeuroAnalyzer.jl](https://codeberg.org/AdamWysokinski/NeuroAnalyzer.jl/issues) (preferred method) or GitHub [JuliaHealth/NeuroAnalyzer.jl](https://github.com/JuliaHealth/NeuroAnalyzer.jl/issues) issues page.

Before filing an issue please:

- check that there are no similar existing issues already
- check that your version is up to date

If you want to report a bug (crashing code, incorrect results, speed issues), include your version and system information, and all relevant information. If possible, condense your bug into the shortest example possible that the maintainers can replicate, a so-called "minimal working example" or MWE.

If you want to suggest a new feature, for example functionality that other packages offer already, include supplementary material such as example images if possible, so it's clear what you are asking for.

Do not attach recordings that contain patient data. Names and dates of birth are often stored in the file header.

## Pull requests

- Start from the `devel` branch and open the pull request against it, not against `main`.
- Add a short but meaningful description of the changes.
- File a separate pull request for each feature, to keep the complexity down and time to merge short.
- Open a draft pull request if you want to discuss your approach first.

To work on the code, clone the development branch and install its dependencies:

```sh
git clone -b devel https://codeberg.org/AdamWysokinski/NeuroAnalyzer.jl
cd NeuroAnalyzer.jl
julia --project -e 'using Pkg; Pkg.instantiate()'
```

## Code

- Exported functions need a docstring that describes the arguments and the returned values.
- Functions that use random numbers take the generator as a keyword argument: `rng::AbstractRNG = Random.default_rng()`.
- Formatting rules are in [`.JuliaFormatter.toml`](.JuliaFormatter.toml). Do not reformat code that your pull request does not otherwise change.

## Tests

Please add tests (where appropriate) to ensure that your code is working as expected. They are in the [`test`](test) directory, one file per module.

Run all tests:

```sh
julia --project -e 'using Pkg; Pkg.test()'
```

Run only selected files, e.g. `test/process.jl` and `test/analyze.jl`:

```sh
julia --project -e 'using Pkg; Pkg.test(; test_args = ["process", "analyze"])'
```

The first run downloads about 1.5 GB of test files. The files are tested in parallel; the number of processes and their threads can be set with the environment variables described in [`test/runtests.jl`](test/runtests.jl).

`Pkg.test()` stops testing a file at its first problem. To run all tests on another computer without stopping on errors, and save the report, logs and details of the system to one archive that can be shared:

```sh
julia scripts/neuroanalyzer_tests.jl
```

## License

Contributions are distributed under the license of the project, [The 2-Clause BSD License](LICENSE).
