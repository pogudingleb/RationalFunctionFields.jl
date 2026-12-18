@testset "Effective variables" begin
    R, (unused1, x, unused2, y, unused3) =
        polynomial_ring(QQ, ["unused1", "x", "unused2", "y", "unused3"])
    RFF = RationalFunctionFields

    # The common factor and singleton component do not affect the generated field.
    F = RationalFunctionField([
        [unused1 * (x + 1), unused1 * y],
        [unused3],
    ])
    @test string.(gens(RFF.ParamPunPam.parent_params(F.oms))) == ["x", "y"]
    @test nvars(RFF.ParamPunPam.parent_params(F.oms_membership)) == 5
    @test field_contains(F, [y // (x + 1), unused1 // one(R)], 0.99) == [true, false]
    @test RFF.field_contains_mod_p(F, [y // (x + 1), unused1 // one(R)]) == [true, false]
    fraction_basis = RFF.groebner_basis_coeffs(F)
    @test all(f -> parent(numerator(f)) == R, generators(fraction_basis))
    @test fields_equal(F, fraction_basis, 0.99)

    G = RationalFunctionField([x + y, x * y])
    @test string.(gens(RFF.ParamPunPam.parent_params(G.oms))) == ["x", "y"]
    computed = RFF.groebner_basis_coeffs(G)
    cached = RFF.groebner_basis_coeffs(G)
    @test all(f -> parent(numerator(f)) == R, generators(computed))
    @test Set(generators(computed)) == Set(generators(cached))
    @test fields_equal(G, computed, 0.99)
    polys = RFF.polynomial_generators(G, 2)
    @test Set(polys) == Set([x + y, x * y] .// one(R))
    @test all(f -> parent(numerator(f)) == R, polys)

    simplified = simplified_generating_set(G, simplify = :strong)
    @test all(f -> parent(numerator(f)) == R, simplified)
    @test fields_equal(G, RationalFunctionField(simplified), 0.99)

    one_variable = RationalFunctionField([x // (x + 1)])
    @test string.(gens(RFF.ParamPunPam.parent_params(one_variable.oms))) == ["x"]
    @test fields_equal(one_variable, RFF.groebner_basis_coeffs(one_variable), 0.99)

    constant = RationalFunctionField([[unused1, 3 * unused1]])
    @test isempty(simplified_generating_set(constant))
    @test isempty(RFF.polynomial_generators(constant, 2))
    @test RFF.groebner_basis_coeffs(constant) === constant

    full = RationalFunctionField([unused1 + x + unused2 + y + unused3])
    @test nvars(RFF.ParamPunPam.parent_params(full.oms)) == 5
end
