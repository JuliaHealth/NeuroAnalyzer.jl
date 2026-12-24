# Directory with the test files: `testfiles_path`
#
# The test files are published as several artifacts (see scripts/publish_artifacts.sh), each with
# some of the subdirectories of neuroanalyzer-test-files. They are joined here with links in a
# temporary directory. The artifacts must not be changed: copy the files before editing them; a
# whole subdirectory is a link, copy it with cp(...; follow_symlinks = true).
#
# The artifacts are lazy (not downloaded when NeuroAnalyzer is installed): the missing ones are
# downloaded here (about 1.5 GB at the first run). Pkg is used instead of artifact"...", which
# would require LazyArtifacts as an additional dependency.

using Pkg.Artifacts: ensure_artifact_installed

global testfiles_path = mktempdir()
for tf_group in ("meg", "bids", "eeg", "nwb", "other")
    tf_artifact = ensure_artifact_installed(
        "NeuroAnalyzer_test-files-$tf_group",
        joinpath(@__DIR__, "..", "Artifacts.toml"),
    )
    tf_dir = joinpath(tf_artifact, "neuroanalyzer-test-files")
    for tf_name in readdir(tf_dir)
        tf_src, tf_dst = joinpath(tf_dir, tf_name), joinpath(testfiles_path, tf_name)
        try
            symlink(tf_src, tf_dst; dir_target = isdir(tf_src))
        catch
            # Windows: links may require administrator rights
            cp(tf_src, tf_dst)
        end
    end
end
