using BackgroundCosmology
using Documenter
using DocumenterVitepress

const REPO = "github.com/binado/BackgroundCosmology.jl"
const DEVBRANCH = "main"

makedocs(;
    root = @__DIR__,
    sitename = "BackgroundCosmology.jl",
    modules = [BackgroundCosmology],
    checkdocs = :public,
    pages = [
        "Home" => "index.md",
        "Getting Started" => "getting-started.md",
        "Tutorials" => [
            "Curved Cosmologies" => "tutorials/curvature.md",
            "Grids and Interpolation" => "tutorials/grids-and-interpolation.md",
            "Quadrature and Autodiff" => "tutorials/quadrature-and-autodiff.md",
            "Compiling with Reactant" => "tutorials/reactant.md",
        ],
        "API Reference" => "api.md",
    ],
    format = DocumenterVitepress.MarkdownVitepress(; repo = REPO, devbranch = DEVBRANCH),
)

if get(ENV, "GITHUB_ACTIONS", "") == "true" && !isempty(get(ENV, "GITHUB_TOKEN", ""))
    DocumenterVitepress.deploydocs(;
        root = @__DIR__,
        repo = REPO,
        target = "build",
        branch = "gh-pages",
        devbranch = DEVBRANCH,
        push_preview = false,
    )
end
