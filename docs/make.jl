using ExchangeClearing
using Documenter

DocMeta.setdocmeta!(ExchangeClearing, :DocTestSetup, :(using ExchangeClearing); recursive=true)

makedocs(;
    modules=[ExchangeClearing],
    authors="Nigel Randsley",
    sitename="ExchangeClearing.jl",
    repo=Remotes.GitHub("randsley", "ExchangeClearing.jl"),
    format=Documenter.HTML(;
        canonical="https://randsley.github.io/ExchangeClearing.jl",
        edit_link="main",
    ),
    pages=[
        "Home" => "index.md",
        "Theory" => "theory.md",
        "API" => "api.md",
    ],
)

deploydocs(;
    repo="github.com/randsley/ExchangeClearing.jl",
    devbranch="main",
)
