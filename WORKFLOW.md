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

1. WEB, `main`: finish the changelog: date, "MINOR release" or "PATCH release", 4-5 most important changes.
2. NA `README.md` and the download page: change the example version.
3. Commit everything in NA and WEB.
4. Start Docker.
5. NA:

   ```sh
   scripts/create_release_STABLE.sh 0.27.0
   ```

6. New data files of tutorials? In their folder: `rsync -a --delete files-devel/ files/`
7. WEB:

   ```sh
   ./update_site.sh --all
   ```

8. Look at the published site.

## Right after the release

1. NA:

   ```sh
   scripts/create_release_DEVEL.sh 0.27.1
   ```

2. WEB, `main`: add an empty changelog section for 0.27.1, `./update_site.sh`.
3. WEB: `git checkout devel`, `git merge main`.

## Which version number is next?

- Old scripts still work and give the same results: 0.27.1.
- Otherwise: 0.28.0. If `devel` is already 0.27.1-dev, change it to 0.28.0-dev in `Project.toml`, in `src/NeuroAnalyzer.jl` (`_VER`) and in the changelog.
