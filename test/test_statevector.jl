using Test
using LinearAlgebra: norm, normalize!
using QuantumInterface: GenericBasis, StateVector

struct BareState{B,T} <: StateVector{B,T}
    basis::B
    data::T
end

@testset "StateVector fallbacks" begin
    state = BareState(GenericBasis(2), [1.0, 0.0])
    @test_throws ArgumentError -state
    @test_throws ArgumentError norm(state)
    @test_throws ArgumentError normalize!(state)
end
