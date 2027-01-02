using Test
using TestSetExtensions

import AbstractAlgebra
using Nemo

using ParamPunPam

function get_test_files()
    result = Vector{String}()
    for (dir, _, files) in walkdir("./")
        for fname in files
            if fname != "runtests.jl" && endswith(fname, ".jl")
                push!(result, dir * "/" * fname)
            end
        end
    end
    return result
end

# A 63-bit prime field used across the tests. The prime does not fit into a
# machine word on 32-bit systems, so the field is backed by ZZRingElem there.
const P62 = ZZ(2)^62 + 135
const F62 = Sys.WORD_SIZE == 64 ? Nemo.Native.GF(UInt(P62)) : Nemo.Native.GF(P62)

@info "Testing started"

all_tests = get_test_files()
if !isempty(ARGS)
    all_tests = ARGS
end

@time @testset "All the tests" verbose = true begin
    for test_file in all_tests
        include(test_file)
    end
end
