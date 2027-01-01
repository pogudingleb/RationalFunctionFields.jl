const WIDE_PRIME = typemax(UInt64) - 58
const START_PRIME = Sys.WORD_SIZE == 64 ? WIDE_PRIME : typemax(UInt32) - 4

mutable struct ModularTracker{F}
    # Current finite field
    finite_field::F
    # The product of all used prime numbers but the last one
    modulo::BigInt

    used_primes::Vector{UInt64}
end

ModularTracker(K::Union{Nemo.fpField, Nemo.FpField}) = ModularTracker(K, BigInt(1), UInt64[])
ModularTracker(blackbox) = ModularTracker(Nemo.Native.GF(START_PRIME))

prime_field_like(::Nemo.fpField, p::UInt64) = Nemo.Native.GF(UInt(p))
prime_field_like(::Nemo.FpField, p::UInt64) = Nemo.Native.GF(Nemo.ZZ(p))

function find_next_lucky_prime!(mt::ModularTracker)
    current_prime = UInt64(BigInt(characteristic(mt.finite_field)))
    next_prime = Primes.prevprime(current_prime - 1)
    push!(mt.used_primes, current_prime)
    mt.finite_field = prime_field_like(mt.finite_field, next_prime)
    nothing
end
