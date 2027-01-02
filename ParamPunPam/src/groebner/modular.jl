# The largest prime below 2^64. The same primes are used on all architectures.
const START_PRIME = typemax(UInt64) - 58

# Nemo.fpField stores residues in machine words, which is fast but limits the
# characteristic to 32 bits on 32-bit systems. There, use Nemo.FpField instead.
if Sys.WORD_SIZE == 64
    prime_field(p::UInt64) = Nemo.Native.GF(p)
else
    prime_field(p::UInt64) = Nemo.Native.GF(Nemo.ZZ(p))
end

mutable struct ModularTracker{F}
    # Current finite field
    finite_field::F
    # The product of all used prime numbers but the last one
    modulo::BigInt

    used_primes::Vector{UInt64}

    function ModularTracker(blackbox)
        finite_field = prime_field(START_PRIME)
        new{typeof(finite_field)}(finite_field, BigInt(1), UInt64[])
    end
end

function find_next_lucky_prime!(mt::ModularTracker)
    current_prime = UInt64(BigInt(characteristic(mt.finite_field)))
    next_prime = Primes.prevprime(current_prime - 1)
    push!(mt.used_primes, current_prime)
    mt.finite_field = prime_field(next_prime)
    nothing
end
