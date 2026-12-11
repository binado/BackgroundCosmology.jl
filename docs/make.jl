using BackgroundCosmology
using Documenter
using DocumenterVitepress

const REPO = "github.com/binado/BackgroundCosmology.jl"
const DEVBRANCH = "main"

makedocs(;
    sitename = "BackgroundCosmology.jl",
    modules = [BackgroundCosmology],
    checkdocs = :public,
    pages = [
        "Home" => "index.md",
        "Getting Started" => "getting-started.md",
        "API Reference" => "api.md",
    ],
    format = DocumenterVitepress.MarkdownVitepress(; repo = REPO, devbranch = DEVBRANCH),
)

DocumenterVitepress.deploydocs(;
    repo = REPO,
    target = "build",
    branch = "gh-pages",
    devbranch = DEVBRANCH,
    push_preview = false,
)
