@testset "Exact interpolation and reconstruction beyond a 32-bit field" begin
    Ra, a = polynomial_ring(QQ, ["a$i" for i in 1:10])
    Rx, (x,) = polynomial_ring(fraction_field(Ra), ["x"])
    c = (ZZ(2)^40 + 13) // (ZZ(2)^40 + 87)
    f = x + c * (a[10]^7 + 2*a[1] + 1) // (a[9]^6 + 1)
    @test paramgb([f]) == [f]
end

@testset "Exact coefficient recovery with small interpolation degrees" begin
    Ra, (a,) = polynomial_ring(QQ, ["a"])
    Rx, (x,) = polynomial_ring(fraction_field(Ra), ["x"])
    c = (ZZ(2)^40 + 13) // (ZZ(2)^40 + 87)
    f = x + c * a
    @test paramgb([f]) == [f]
end
