# Makes every figure of the talk, each script in a fresh module (no clashing globals). A script that fails is
# reported and the others still run. From the PanArcticShenanigans worktree in runs.toml (panarctic-figures), in a
# CPU REPL started with `julia --project=.`:
#
#   include("/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-tools/Poulin_Slides/2026-12-14_ECCC/make_all.jl")
#
# One figure only: set `slides_only = ["fig_gateways.jl"]` before the include.

slides_scripts = isdefined(Main, :slides_only) ? Main.slides_only :
                 ["fig_gateways.jl", "fig_year_to_year.jl", "fig_domain_map.jl"]

for script in slides_scripts
    path = joinpath(@__DIR__, script)
    name = Symbol("Slides_", replace(splitext(script)[1], "fig_" => ""), "_", string(round(Int, time()) % 100000))
    @info "Running $script in module $name"
    try
        Core.eval(Main, Expr(:module, true, name, Expr(:block, :(include($path)))))
    catch err
        @error "$script failed" exception = (err, catch_backtrace())
    end
end
