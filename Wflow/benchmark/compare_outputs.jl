# Compare all raw NetCDF values (including inactive cells) and CSV bytes.
using Wflow: NCDatasets

function check_outputs(before, after)
    files(path) = sort(filter(f -> endswith(f, ".nc") || endswith(f, ".csv"), readdir(path)))
    names = files(before)
    @assert !isempty(names) && names == files(after)
    for name in names
        a, b = joinpath(before, name), joinpath(after, name)
        if endswith(name, ".csv")
            @assert read(a) == read(b) name
            println(name, " identical CSV")
            continue
        end
        NCDatasets.NCDataset(a) do left
            NCDatasets.NCDataset(b) do right
                @assert Set(keys(left)) == Set(keys(right)) name
                for key in keys(left)
                    x = NCDatasets.variable(left, key)
                    y = NCDatasets.variable(right, key)
                    @assert NCDatasets.dimnames(x) == NCDatasets.dimnames(y) key
                    @assert size(x) == size(y) && eltype(x) == eltype(y) key
                    @assert isequal(x[:], y[:]) (name, key)
                end
                println(name, " identical values for ", length(keys(left)), " variables")
            end
        end
    end
end

check_outputs(ARGS...)
