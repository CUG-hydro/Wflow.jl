function build6()
    for name in ("dual6","pipe6","split6")
        src=joinpath(@__DIR__,name*".c")
        dest=joinpath(@__DIR__,name*".so")
        run(`gcc -O3 -fPIC -shared -ffp-contract=off -mavx512f -mavx512dq $src -o $dest`)
    end
end
build6()
