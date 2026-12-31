using QuantumInterface
using QuantumInterface: Basis, SumBasis, StateVector, embed, identityoperator, reduced, traceout!
using LinearAlgebra: norm, normalize!
using Test
using JET

@testset "JET checks" begin
    interface_methods = (
        # These methods delegate to operations provided by downstream packages.
        which(embed, (SumBasis, Any, Any)),
        which(traceout!, (StateVector, Any)),
        which(reduced, (Any, Any)),
        which(identityoperator, (Basis,)),
        which(identityoperator, (Basis, Basis)),
        which(*, (StateVector, Number)),
        which(adjoint, (StateVector,)),
        # These fallbacks call arithmetic_unary_error, currently defined only for operators.
        which(-, (StateVector,)),
        which(norm, (StateVector,)),
        which(normalize!, (StateVector,)),
    )
    JET.test_package(QuantumInterface;
        target_modules = (QuantumInterface,),
        ignored_modules = JET.LastFrameMethod.(interface_methods),
    )
end
