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

1. WEB, `main`: finish the changelog: 4-5 most important changes. The script replaces "unreleased" with the date.
2. NA `README.md` and the download page: change the example version.
3. Start Docker.
4. NA (commits and pushes all changes in NA and WEB, copies the data files of tutorials from `files-devel` to `files`, publishes the website and continues `devel` as 0.27.0-dev; in WEB, it adds the empty changelog section `## v0.27.1 (unreleased)` on `main` and switches to `devel`, with `main` merged and `tutorials/files` linked to `files-devel`):

   ```sh
   scripts/create_release.sh 0.27.0
   ```

5. Look at the published site.

If the script could not do the last steps in WEB:

1. `main`: add the empty changelog section and commit it.
2. `git checkout devel`, `git merge main`, `./update_site.sh` (it links `tutorials/files` to `files-devel`).

The changelog section is for a patch release. If the next release is a minor one, `create_release.sh 0.28.0` corrects the number in the heading.

## Which version number is next?

`devel` has the number of the last release with `-dev` (0.27.0-dev). The new number is chosen at the release:

- Old scripts still work and give the same results: 0.27.1.
- Otherwise: 0.28.0.
