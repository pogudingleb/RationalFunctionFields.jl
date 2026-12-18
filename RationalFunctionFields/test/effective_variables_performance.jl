using Random

@testset "Effective-variable efficiency" begin
    RFF = RationalFunctionFields
    PPP = RFF.ParamPunPam
    R, xs = polynomial_ring(QQ, ["v$i" for i = 1:80])
    x, y = xs[4], xs[72]
    fields = [
        RationalFunctionField([x // (x + 1)]),
        RationalFunctionField([x + y, x * y]),
    ]
    check_timing = get(ENV, "RFF_PERFORMANCE_TESTS", "0") == "1"
    samples = check_timing ? 7 : 3

    for (field, nactive) in zip(fields, (1, 2))
        reduced = field.oms
        full = IdealOMS(field.dennums)
        @test nvars(PPP.parent_params(reduced)) == nactive
        @test nvars(PPP.parent_params(full)) == 80

        # Warm up both paths before measuring, and use the same random choices.
        for oms in (reduced, full)
            Random.seed!(42)
            PPP.paramgb(oms, up_to_degree = (2, 2))
        end
        measurements = map((reduced, full)) do oms
            map(1:samples) do _
                Random.seed!(42)
                GC.gc()
                @timed PPP.paramgb(oms, up_to_degree = (2, 2))
            end
        end
        reduced_runs, full_runs = measurements
        coefficients_in_ambient(gb) = Set(
            RFF.parent_ring_change(c, R) for poly in gb for c in coefficients(poly)
        )
        @test coefficients_in_ambient(first(reduced_runs).value) ==
              coefficients_in_ambient(first(full_runs).value)
        @test reduced.stats.n_spec_mod_p > 0
        @test full.stats.n_spec_mod_p > 0

        reduced_bytes = minimum(run.bytes for run in reduced_runs)
        full_bytes = minimum(run.bytes for run in full_runs)
        @test 2 * reduced_bytes < full_bytes

        reduced_time = sort([run.time for run in reduced_runs])[cld(samples, 2)]
        full_time = sort([run.time for run in full_runs])[cld(samples, 2)]
        @info "Parametric GB efficiency" nactive reduced_bytes full_bytes reduced_time full_time
        if check_timing
            @test reduced_time < 0.75 * full_time
        end
    end
end
