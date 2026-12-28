# Rewrite Artifacts.toml of NeuroAnalyzer.jl from the local artifact archives.
#
# For every artifact the archive neuroanalyzer-<name>-dev.tar.gz or, for a stable release,
# neuroanalyzer-<name>-<version>.tar.gz (version from Project.toml, see publish_artifacts.sh) is read
# from the folder public/ of the artifacts directory and its entry is replaced: git-tree-sha1, download URL and sha256.
# Test files that have not changed since the previous release: the archive of that release is used.
# Each artifact has two download sources: neuroanalyzer.org and, if it is not available, the mirror
# (public Nextcloud folder, see publish_artifacts.sh).
# Entries of artifacts that are not listed below are removed. The test files are lazy artifacts: they are not downloaded
# when NeuroAnalyzer is installed, only when the tests are run (test/testfiles.jl).
#
# usage: julia update_artifacts.jl <dev|stable> [--keep-tree]
#   dev          use the "-dev" archives
#   stable       use the stable archives
#   --keep-tree  fail if the contents of an artifact (git-tree-sha1) would change; used for
#                stable releases, which must ship the artifacts that devel was tested with
#
# environment:
#   NA_DIR            NeuroAnalyzer.jl checkout (default: parent of this script directory)
#   NA_ARTIFACTS_DIR  artifacts directory, the archives are in its folder public/ (default:
#                     ../NeuroAnalyzer-artifacts next to the NeuroAnalyzer.jl checkout)

using Pkg.Artifacts: bind_artifact!, unbind_artifact!
using Pkg.TOML
using SHA
using Tar

const BASE_URL = "https://neuroanalyzer.org/artifacts"
# mirror with the same archives, also in publish_artifacts.sh
const MIRROR_URL = "https://nx67084.your-storageshare.de/public.php/dav/files/iepFn4BT5js9BHY"
# Artifacts.toml entry => archive base name; the top-level directory inside the archives of the test
# files is neuroanalyzer-test-files (parts of one directory, see publish_artifacts.sh)
const ARTIFACTS = [
    "NeuroAnalyzer_resources" => "neuroanalyzer-resources",
    [
        "NeuroAnalyzer_test-files-$g" => "neuroanalyzer-test-files-$g" for
        g in ("meg", "bids", "eeg", "nwb", "other")
    ]...,
]

# URLs of the archives of the previous release (Artifacts.toml of its tag), without those of the
# mirror: sha256 => URL; the same rule is in publish_artifacts.sh
function previous_urls(na_dir::String, version::String)
    tags = filter(contains(r"^\d+\.\d+\.\d+$"), readlines(`git -C $na_dir tag`))
    filter!(t -> VersionNumber(t) < VersionNumber(version), tags)
    isempty(tags) && return Dict{String, String}()
    tag = argmax(VersionNumber, tags)
    toml = TOML.parse(read(`git -C $na_dir show refs/tags/$tag:Artifacts.toml`, String))
    return Dict{String, String}(
        d["sha256"] => d["url"] for a in values(toml) for d in get(a, "download", []) if
        startswith(d["url"], BASE_URL)
    )
end

function main(args)
    channel = isempty(args) ? "" : args[1]
    channel in ("dev", "stable") ||
        error("usage: julia update_artifacts.jl <dev|stable> [--keep-tree]")
    keep_tree = "--keep-tree" in args[2:end]

    # NA_DIR: set when the script is run from a copy (release scripts)
    na_dir = get(ENV, "NA_DIR", dirname(@__DIR__))
    toml_file = joinpath(na_dir, "Artifacts.toml")
    art_dir = joinpath(
        get(ENV, "NA_ARTIFACTS_DIR", joinpath(dirname(na_dir), "NeuroAnalyzer-artifacts")),
        "public",
    )
    isfile(toml_file) || error("$toml_file not found")
    isdir(art_dir) ||
        error("folder with the archives $art_dir not found (set NA_ARTIFACTS_DIR)")

    old = TOML.parsefile(toml_file)
    version = TOML.parsefile(joinpath(na_dir, "Project.toml"))["version"]
    channel == "stable" && occursin("-", version) &&
        error("stable requires a stable version in Project.toml (found: $version)")
    previous = channel == "dev" ? Dict{String, String}() : previous_urls(na_dir, version)

    # archive, URL and sha256 of each artifact; all are checked before Artifacts.toml is modified
    archives = map(ARTIFACTS) do (name, base)
        # the stable archives are copies of the "-dev" ones
        archive = joinpath(art_dir, "$base-dev.tar.gz")
        isfile(archive) || error("archive not found: $archive")
        sha = bytes2hex(open(sha256, archive))
        channel == "dev" && return (name, archive, "$BASE_URL/$base-dev.tar.gz", sha)
        startswith(base, "neuroanalyzer-test-files") &&
            haskey(previous, sha) &&
            return (name, archive, previous[sha], sha)
        # each release has its own archives, so that old releases can still be installed and tested
        archive = joinpath(art_dir, "$base-$version.tar.gz")
        isfile(archive) || error("archive not found: $archive")
        bytes2hex(open(sha256, archive)) == sha ||
            error("$archive differs from the \"-dev\" archive")
        return (name, archive, "$BASE_URL/$base-$version.tar.gz", sha)
    end

    for (name, archive, url, sha) in archives
        @info "$name: $archive"

        # the tree hash takes long for large archives: reuse it if the archive is unchanged
        old_entry = get(old, name, Dict{String, Any}())
        old_tree = get(old_entry, "git-tree-sha1", "")
        old_sha = [get(d, "sha256", "") for d in get(old_entry, "download", [])]
        tree = if !isempty(old_tree) && sha in old_sha
            old_tree
        else
            # git-tree-sha1 is the git hash of the unpacked tree (empty directories are ignored)
            open(`pigz -dc $archive`) do io
                return Tar.tree_hash(io; skip_empty = true)
            end
        end

        if !isempty(old_tree) && tree != old_tree
            keep_tree && error(
                "$name: contents differ from those referenced in Artifacts.toml ($old_tree → $tree). Publish the artifacts on devel first (scripts/publish_artifacts.sh).",
            )
            @info "$name: contents changed ($old_tree → $tree)"
        end

        mirror_url = "$MIRROR_URL/$(basename(url))"
        bind_artifact!(
            toml_file,
            name,
            Base.SHA1(tree);
            download_info = [(url, sha), (mirror_url, sha)],
            lazy = startswith(name, "NeuroAnalyzer_test-files"),
            force = true,
        )
        println("  git-tree-sha1 = $tree")
        println("  url           = $url")
        println("  mirror        = $mirror_url")
        println("  sha256        = $sha")
    end

    for name in keys(old)
        name in first.(ARTIFACTS) && continue
        unbind_artifact!(toml_file, name)
        @info "$name: removed"
    end

    return nothing
end

main(ARGS)
