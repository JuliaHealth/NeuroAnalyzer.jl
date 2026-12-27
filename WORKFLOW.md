# Workflow

`NA` = `NeuroAnalyzer.jl`, `WEB` = `neuroanalyzer.org`.

## Every day

1. NA, branch `devel`: change the code and its tests.
2. NA: run the tests of what you changed:

   ```sh
   julia --project=. -e 'using Pkg; Pkg.test(; test_args = ["model"])'
   ```

3. WEB, branch `main`: add a line to `changelog.qmd`.
4. WEB, branch `devel`: write or change the tutorial.
5. NA: commit, `git push codeberg devel`.
6. WEB: `./update_site.sh` on each branch that you changed.

Mistake on a published page: correct it in WEB on `main`, then `./update_site.sh`.

## Release (e.g. 0.27.0)

1. WEB, `main`: finish the changelog: "MINOR release" or "PATCH release", 4-5 most important changes. The script replaces "unreleased" with the date.
2. NA `README.md` and the download page: change the example version.
3. New data files of tutorials? In their folder: `rsync -a --delete files-devel/ files/`
4. Commit everything in NA and WEB.
5. Start Docker.
6. NA (also publishes the website and continues `devel` as 0.27.0-dev):

   ```sh
   scripts/create_release.sh 0.27.0
   ```

7. Look at the published site.

## Right after the release

1. WEB, `main`: add an empty changelog section, e.g. `## v0.27.1 (unreleased)`, `./update_site.sh`.
2. WEB: `git checkout devel`, `git merge main`.

## Which version number is next?

`devel` has the number of the last release with `-dev` (0.27.0-dev). The new number is chosen at the release:

- Old scripts still work and give the same results: 0.27.1.
- Otherwise: 0.28.0.
