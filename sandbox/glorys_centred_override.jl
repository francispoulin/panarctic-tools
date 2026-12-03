# Patch 167 (NumericalEarth: GLORYS's native cells centred on the file's points, level centres at GLORYS's depths) as
# method overrides, to test it in a running REPL without changing the installed NumericalEarth (no Pkg operation, so
# the shared depot is untouched). Same code as patches/167-ne-glorys-centred-native-grid.patch.
#
#   include("../panarctic-tools/sandbox/glorys_centred_override.jl")
#
# then run anything in a NEW module (e.g. Day0SameGrid2): code already compiled keeps the old methods.

using NumericalEarth

@eval NumericalEarth.DataWrangling.GLORYS begin
    Base.size(::GLORYSDataset, variable) = (4320, 2041, 50)
    Base.size(::GLORYSMetadatum) = (4320, 2041, 50, 1)

    DataWrangling.inpainted_metadata_filename(metadata::GLORYSMetadatum) =
        string(metadata_prefix(metadata.dataset, metadata.name, metadata.dates, metadata.region), "_inpainted_centred.jld2")

    DataWrangling.longitude_interfaces(::GLORYSMetadata) = (-180 - 1/24, 180 - 1/24)
    DataWrangling.latitude_interfaces(::GLORYSMetadata) = vcat(range(-80 - 1/24, step = 1/12, length = 2041), 90)

    function DataWrangling.z_interfaces(metadata::GLORYSMetadata)
        metadata.name ∈ GLORYS_surface_variables && return (-1.0, 0.0)
        paths = metadata_path(metadata)
        path = paths isa AbstractVector ? first(paths) : paths
        ds = Dataset(path)
        depth = Float64.(ds["depth"][:])
        close(ds)
        top = first(depth) < 1 ? 0.0 : (3 * depth[1] - depth[2]) / 2
        zf = accumulate((f, d) -> 2d - f, depth; init = top)
        issorted(vcat(top, zf); lt = ≤) || error("GLORYS's levels $depth give no increasing interfaces")
        return -reverse(vcat(top, zf))
    end
end

@info "GLORYS overrides (patch 167) loaded: native cells centred on GLORYS's points"
