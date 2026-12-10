# Makes every figure of the talk, each script in a fresh module (no clashing globals). A script that fails is
# reported and the others still run. From the PanArcticShenanigans worktree in runs.toml (panarctic-figures), in a
# CPU REPL started with `julia --project=.`:
#
#   include("/mnt/autofs/bow.math/scratch/fpoulin/software/panarctic-tools/Poulin_Slides/2026-12-14_ECCC/make_all.jl")
#
# One figure only: set `slides_only = ["fig_gateways.jl"]` before the include.

using Dates

slides_scripts = isdefined(Main, :slides_only) ? Main.slides_only :
                 ["fig_gateways.jl", "fig_year_to_year.jl", "fig_domain_map.jl", "fig_evp_convergence.jl",
                  "fig_title_ice_drift.jl", "fig_sea_ice.jl", "fig_ice_drift_compare.jl"]

slides_log = joinpath(@__DIR__, "figures", "make_all.log")
write(slides_log, "make_all.jl, $(Dates.now())\n")

for script in slides_scripts
    path = joinpath(@__DIR__, script)
    name = Symbol("Slides_", replace(splitext(script)[1], "fig_" => ""), "_", string(round(Int, time()) % 100000))
    @info "Running $script in module $name"
    try
        Core.eval(Main, Expr(:module, true, name, Expr(:block, :(include($path)))))
    catch err
        bt = catch_backtrace()
        @error "$script failed (details in $slides_log)" exception = (err, bt)
        open(slides_log, "a") do io
            println(io, "\n===== $script failed\n")
            showerror(io, err, bt)
            println(io)
        end
    end
end
