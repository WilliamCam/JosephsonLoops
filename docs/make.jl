# Build the documentation.
#
#     julia --project=docs -e 'using Pkg; Pkg.instantiate()'   # once
#     julia --project=docs docs/make.jl
#
# The site is written to docs/site (not docs/build, which holds other material). Open
# docs/site/index.html in a browser. The GitHub Actions workflow in .github/workflows/docs.yml
# runs the same script and publishes the result to the gh-pages branch.

using Documenter
using JosephsonLoops

makedocs(
    sitename = "JosephsonLoops.jl",
    modules = [JosephsonLoops],
    authors = "William Campbell and contributors",
    repo = Remotes.GitHub("WilliamCam", "JosephsonLoops"),
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        edit_link = "main",
        canonical = "https://WilliamCam.github.io/JosephsonLoops",
    ),
    build = "site",
    # edit links need the commit of the remote repository, which only the CI checkout can supply
    remotes = get(ENV, "CI", nothing) == "true" ? Dict() : nothing,
    pages = [
        "Home" => "index.md",
        "Installation" => "installation.md",
        "Quick start" => "quickstart.md",
        "Manual" => [
            "Circuits and units" => "circuits.md",
            "Time domain" => "time-domain.md",
            "Harmonic balance" => "harmonic-balance.md",
            "Small signal analysis" => "small-signal.md",
        ],
        "Examples" => "examples.md",
        "API reference" => "api.md",
        "Current status" => "status.md",
        "References" => "references.md",
    ],
    # the package has no doctests yet and a few internal names have no docstring
    warnonly = [:missing_docs, :cross_references],
)

deploydocs(
    repo = "github.com/WilliamCam/JosephsonLoops.git",
    target = "site",
    devbranch = "main",
    push_preview = false,
)
