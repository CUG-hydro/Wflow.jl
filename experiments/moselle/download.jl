using Downloads,SHA
cd(@__DIR__)
mkpath("data/input")
for line in eachline("checksums.txt")
    sha,file=split(line)
    if !isfile(file)
        Downloads.download("https://github.com/visr/wflow-artifacts/releases/download/v1.0.0/"*basename(file),file)
    end
    @assert bytes2hex(open(sha256,file))==sha
end
