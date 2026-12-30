using Documenter, DocumenterVitepress
using GeoValaisWallis3D

# The hero image of the home page, docs/src/public/hero.webp, is the fence diagram of figures/curvilinear/overview.jpg
# without title and legend, on a transparent background. Redo it when that figure changes (ImageMagick):
#   magick figures/curvilinear/overview.jpg -crop 1840x1050+20+58 +repage -alpha set -fuzz 6% -fill none \
#     -draw "color 0,0 floodfill" -draw "color 1839,0 floodfill" -draw "color 0,1049 floodfill" \
#     -draw "color 1839,1049 floodfill" -trim +repage -resize 900x -quality 85 docs/src/public/hero.webp

# The images stay next to the scripts that make them (figures/<grid>/*.jpg): copy them into the docs source.
for grid in ("rectilinear", "curvilinear", "sierre1946", "population", "synthetic_fill", "lgm", "structures", "isostasy")
    src = joinpath(@__DIR__, "..", "figures", grid)
    dst = mkpath(joinpath(@__DIR__, "src", "figures", grid))
    for f in filter(endswith(".jpg"), readdir(src))
        cp(joinpath(src, f), joinpath(dst, f); force = true)
    end
end

makedocs(;
    modules = [GeoValaisWallis3D],
    authors = "Thibault Duretz and contributors",
    sitename = "GeoValaisWallis3D.jl",
    format = DocumenterVitepress.MarkdownVitepress(;
        repo = "github.com/tduretz/GeoValaisWallis3D.jl",
        devbranch = "main",
        devurl = "dev",
    ),
    pages = [
        "Home" => "index.md",
        "Getting started" => "getting_started.md",
        "Data sources" => "data.md",
        "Model" => "model.md",
        "Grids" => [
            "Rectilinear grid" => "rectilinear.md",
            "Curvilinear mesh" => "curvilinear.md",
        ],
        "Topics" => [
            "Geology" => "geology.md",
            "LGM ice" => "glaciation.md",
            "Gravity" => "gravity.md",
            "Seismicity" => "seismicity.md",
            "Population" => "population.md",
            "Seismic subsoil classes" => "subsoil.md",
        ],
        "API reference" => "api.md",
        "References" => "references.md",
    ],
    checkdocs = :exports,
)

DocumenterVitepress.deploydocs(;
    repo = "github.com/tduretz/GeoValaisWallis3D.jl",
    target = joinpath(@__DIR__, "build"),
    branch = "gh-pages",
    devbranch = "main",
    push_preview = true,
)
