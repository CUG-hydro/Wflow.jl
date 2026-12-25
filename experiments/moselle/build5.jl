# Compile locally only after checking that the current host supports this ISA.
function build5()
    VERSION==v"1.11.7" || return false
    Sys.islinux() && Sys.ARCH==:x86_64 && isfile("/proc/cpuinfo") || return false
    cpu=filter(l->startswith(l,"flags"),readlines("/proc/cpuinfo"))
    !isempty(cpu) && all(s->all(f->f in split(s),("avx512f","avx512dq","fma")),cpu) || return false
    gcc=Sys.which("gcc")
    isnothing(gcc) && return false
    for name in ("vec","tile","slope","chain5")
        src=joinpath(@__DIR__,name*".c")
        dest=joinpath(@__DIR__,name*".so")
        run(`$gcc -O3 -fPIC -shared -ffp-contract=off -mavx512f -mavx512dq $src -o $dest`)
    end
    true
end
