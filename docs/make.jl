using Documenter
using BlockBoots

DocMeta.setdocmeta!(BlockBoots, :DocTestSetup, :(using BlockBoots, Random, Statistics); recursive=true)

makedocs(;
    modules=[BlockBoots],
    sitename="BlockBoots.jl",
    authors="Akio Tomiya",
    format=Documenter.HTML(;
        assets=String[],
        edit_link="main",
        prettyurls=get(ENV, "CI", "false") == "true",
    ),
    pages=[
        "Home" => "index.md",
        "Block bootstrap" => "methods.md",
        "Checks" => "checks.md",
        "API" => "api.md",
    ],
    checkdocs=:exports,
)

deploydocs(; repo="github.com/akio-tomiya/BlockBoots.jl", devbranch="main", push_preview=false)
