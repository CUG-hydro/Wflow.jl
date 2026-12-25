const lib9=joinpath(@__DIR__,"drain9.so")
run(`gcc -O3 -fPIC -shared -ffp-contract=off -mavx512f -mavx512dq drain9.c -lmvec -lm -Wl,-z,defs -o $lib9`)
