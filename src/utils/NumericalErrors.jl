module NumericalErrors

using LinearAlgebra: LAPACKException, PosDefException, SingularException
using LineSearches: LineSearchException
using NLsolve: IsFiniteException

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, err::ConvergenceError) = print(io, err.message)

is_numerical_failure(err) = err isa Union{
    ConvergenceError, DomainError, OverflowError, IsFiniteException, LineSearchException,
    LAPACKException, PosDefException, SingularException,
}

end
