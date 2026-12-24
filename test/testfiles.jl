# Directory with the test files: `testfiles_path`
#
# The test files are published as several artifacts (see scripts/publish_artifacts.sh), each with
# some of the subdirectories of neuroanalyzer-test-files. They are joined here with links in a
# temporary directory. The artifacts must not be changed: copy the files before editing them; a
# whole subdirectory is a link, copy it with cp(...; follow_symlinks = true).

using Artifacts

global testfiles_path = mktempdir()
for tf_artifact in (
    artifact"NeuroAnalyzer_test-files-meg",
    artifact"NeuroAnalyzer_test-files-bids",
    artifact"NeuroAnalyzer_test-files-eeg",
    artifact"NeuroAnalyzer_test-files-nwb",
    artifact"NeuroAnalyzer_test-files-other",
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
