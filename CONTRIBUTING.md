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
- Docstrings may contain values of constants (`$_TPT_FS`), but not results of NeuroAnalyzer functions: the reference is built from the source files, without loading the package (`docs/docstrings.jl`).
- Functions that use random numbers take the generator as a keyword argument: `rng::AbstractRNG = Random.default_rng()`.
- Formatting rules are in [`.JuliaFormatter.toml`](.JuliaFormatter.toml). The Julia extension for VS Code/VSCodium reads the same rules from [`JuliaFormat.toml`](JuliaFormat.toml); if you change a rule, change it in both files. Do not reformat code that your pull request does not otherwise change.

### Names of functions: singular or plural

In the name of a function that starts with a verb, the noun (channel, epoch, marker, etc.) is:

- singular if the function works on the items selected with an argument (`ch`, `ep`, `n`, etc.), also when several can be selected: `keep_channel()`, `delete_epoch()`, `edit_marker()`,
- plural if the function works on the whole set, without selecting items, or makes no sense for a single item: `reorder_channels()`, `merge_epochs()`, `sort_epochs()`, `plot_markers()`.

If there is a function for one item and another one for many, both forms are used: `add_marker()`, `add_markers()`.

Names that start with the noun have it in the singular: `channel_info()`, `epoch_stats()`, `epoch_reject()`. Functions that only return a list of values are named after the list: `labels()`, `optode_labels()`.

A function and its in-place version have the same name: `keep_channel()`, `keep_channel!()`.

### Renamed and removed functions: `_deprecated()`

Changes that break scripts or change results are made only in a new minor version (0.27 → 0.28), never in a patch version (0.27.0 → 0.27.1).

When an exported function is renamed or replaced, its old name is kept until the next minor version: a name deprecated in 0.27.0 works in all 0.27.x versions and is removed in 0.28.0. The old function shows a warning and calls the new one:

```julia
"""
    old_name(obj; <keyword arguments>)

Deprecated, use `new_name()` (the same arguments).
"""
function old_name(obj::NA.NEURO; kwargs...)::NA.NEURO
    _deprecated("old_name", "new_name")
    return new_name(obj; kwargs...)
end
```

- Move the old function, with its `export` and docstring, to `src/deprecated/until_<version>.jl`, where `<version>` is the minor version in which it disappears (deprecated in 0.27.x: `until_0.28.jl`). Do not leave it in the file of the module.
- For the first function of a version, create the file and add it to `src/NeuroAnalyzer.jl`: `_VER < v"0.28-" && include("deprecated/until_0.28.jl")`.
- Test the old name in `test/deprecated_until_<version>.jl`: the warning and the same result as that of the new function.
- Describe the change in the changelog, under "Scripts to update": the old name, the new name and the version in which the old one is removed.

Do not keep the old name if a script could run and give a wrong result, or lose data, without an error: the old name now means something else, or the arguments or the returned values are different. Remove such a function at once and describe the change only in the changelog.

The old names stop working when the version number is raised. `scripts/create_release.sh` deletes their files and tests (`scripts/prune_deprecated.sh`); list the removed names in the changelog of that version, under "Scripts to update".

### Work in progress: `_wip()`

`_wip()` as the first statement of a function shows the warning that it is not ready for production use. It is a promise to the user that something is still missing, so it is used only when we know what it is.

Use it in a new exported function (or a new method of a function) if at least one of these is true:

- the results have not been checked against an independent source: another program, a published example, or simulated data with a known answer that were not generated by the same code;
- a part of the function that affects the results is missing or simplified, and the function cannot detect when this matters;
- it was tested only with artificial data, although it reads files or controls devices;
- the arguments or the returned values are expected to change.

Do not use it:

- for limitations of a finished method (describe them in the docstring) or for missing additional features (put them in the [roadmap](https://neuroanalyzer.org/roadmap.html));
- for data or arguments that are not supported: throw an `ArgumentError`;
- if the results are known to be wrong: do not merge the function;
- in internal functions (`_*`), or in functions that are going to be removed (use `_deprecated()`).

Together with `_wip()`:

- add a line to the docstring: `**Work in progress**: ` and what is missing, i.e. what has to be done to remove it;
- add "(WIP)" to the entry in the changelog.

Remove `_wip()` when everything from this line is done, there are tests that check the values of the results (not only their size or type), and the docstring is complete. Remove the line of the docstring in the same change and add "no longer WIP" to the changelog.

A function with `_wip()` may be changed or removed in any version, without a deprecated name. All of them are reviewed before each minor release (`scripts/create_release.sh` lists them): finish the function, keep `_wip()` if there is still a plan to finish it, or remove the function.

### Preferences

The preferences (`verbose`, `progress_bar`, `exclude_bad_channels`, `exclude_bad_segments`, `colors`) can have other values in some tasks (`with_prefs()`). In the code:

- read them with `_verbose()`, `_progress_bar()`, `_exclude_bad_channels()`, `_exclude_bad_segments()` and `_colors()`, not from the globals of the module (`NA.verbose`);
- never change the globals: use `_silent(f)` to call a function without messages, or `with_prefs(f; …)`;
- functions called by a window (mouse, keyboard, sliders) may run in another task, outside the scope of `with_prefs()`: read the preference before, or use `_silent()` in the called function.

### BLAS threads

OpenBLAS has its own threads, separate from the threads of Julia. Rules:

- The number of BLAS threads is set once, when the package is loaded: at most 8. More threads do not make the matrix operations of NeuroAnalyzer faster, and make decompositions of small matrices slower. A number set by the user (`OPENBLAS_NUM_THREADS`) or lower than 8 is not changed.
- A loop with Julia threads (`Threads.@threads`, `Threads.@spawn`) that decomposes matrices (`svd`, `eigen`, `qr`, `cholesky`, `inv`, `pinv`), solves linear equations (`\`) or multiplies large matrices is wrapped in `_blas_serial()`. Otherwise all threads of the loop wait for the same BLAS threads, and the loop may be many times slower:

  ```julia
  _blas_serial() do
      Threads.@threads for i in eachindex(x)
          F[i] = svd(x[i])
      end
  end
  ```

- `BLAS.set_num_threads()` is not called anywhere else: it changes the whole process, also other functions running at the same time. `_blas_serial()` counts its calls and restores the number after the last one.
- Matrix operations outside such loops are not wrapped: large ones (e.g. `bem_solve()`) are faster with several BLAS threads.
- Several processes at the same time (tests, rendering of the tutorials): set `OPENBLAS_NUM_THREADS` and `JULIA_NUM_THREADS`, so that all processes together do not have more threads than the CPU.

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
