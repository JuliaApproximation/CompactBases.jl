using Documenter, CompactBases, LinearAlgebra

isdefined(Main, :NOPLOTS) && NOPLOTS || include("plots.jl")

makedocs(;
    modules=[CompactBases],
    format=Documenter.HTML(assets = [],
                           mathengine = MathJax(Dict(
                               :TeX => Dict(
                                   :equationNumbers => Dict(:autoNumber => "AMS"),
                                   :Macros => Dict(
                                       :defd => "≝",
                                       :abs => ["\\left|#1\\right|", 1],
                                       :vec => ["\\mathbf{#1}", 1],
                                       :mat => ["\\mathsf{#1}", 1],
                                       :conj => ["#1^*", 1],
                                       :im => "\\mathrm{i}",
                                       :diff => ["\\mathrm{d}#1\\,", 1],
                                       :bmat => ["\\begin{bmatrix}#1\\end{bmatrix}", 1],
                                       :ket => ["|#1\\rangle",1],
                                       :bra => ["\\langle#1|",1],
                                       :braket => ["\\langle#1|#2\\rangle",2],
                                       :ketbra => ["|#1\\rangle\\!\\langle#2|",2],
                                       :matrixel => ["\\langle#1|#2|#3\\rangle",3],
                                       :vec => ["\\mathbf{#1}",1],
                                       :mat => ["\\mathsf{#1}",1],
                                       :conj => ["#1^*",1],
                                       :operator => ["\\mathfrak{#1}",1],
                                       :Hamiltonian => "\\operator{H}",
                                       :hamiltonian => "\\operator{h}",
                                       :Lagrangian => "\\operator{L}",
                                       :fock => "\\operator{f}",
                                       :lagrange => ["\\epsilon_{#1}",1],
                                       :vary => ["\\delta_{#1}",1],
                                       :onebody => ["(#1|#2)",2],
                                       :twobody => ["[#1|#2]",2],
                                       :twobodydx => ["[#1||#2]",2],
                                       :direct => ["{\\operator{J}_{#1}}",1],
                                       :exchange => ["{\\operator{K}_{#1}}",1],
                                       :diff => ["\\mathrm{d}#1\\,",1],
                                       :B => ["\\mathrm{B}_{#1,#2}", 2],
                                       :ceil => ["\\left\\lceil #1\\right\\rceil", 1],
                                       :floor => ["\\left\\lfloor #1\\right\\rfloor", 1],
                                       :space => ["\\mathcal{#1}", 1]
                                   )
                               )))),
    pages = [
        "Home" => "index.md",
        "Overview" => "overview.md",
        "Inner products & norms" => "inner_products.md",
        "Operators" => [
            "Diagonal operators" => "diagonal_operators.md",
        ],
        "Densities" => "densities.md",
        "Finite-differences" => [
            "Overview" => "fd_overview.md",
            "Non-uniform grids" => "fd_non_uniform.md",
        ],
        "B-splines" => [
            "Theory" => "bsplines/theory.md",
            "Usage" => [
                "Basis creation" => "bsplines/usage.md",
                "Knot sets" => "bsplines/knot_sets.md",
                "Splines" => [
                    "Spline creation & evaluation" => "bsplines/splines.md",
                    "Function approximation" => "bsplines/function_approximation.md",
                ],
                "Approximating operators" => "bsplines/operators.md",
                "Examples" => [
                    "Differentiating functions" => "bsplines/differentiation.md",
                    "Ordinary differential equations" => "bsplines/odes.md",
                    "Eigenproblems" => "bsplines/eigenproblems.md"
                ]
            ],
        ],
        "FEDVR" => "fedvr.md",
        "Basis transforms" => "basis_transforms.md"
    ],
    repo="https://github.com/JuliaApproximation/CompactBases.jl/blob/{commit}{path}#L{line}",
    sitename="CompactBases.jl",
    authors="Stefanos Carlström <stefanos.carlstrom@gmail.com>",
    doctest=false
)

deploydocs(;
    repo="github.com/JuliaApproximation/CompactBases.jl",
    push_preview = true,
)
