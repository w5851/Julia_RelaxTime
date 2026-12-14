using LinearAlgebra: SymTridiagonal, eigen, dot, norm

# Finite tensor rule for ordinary Float64 states and one layer of tangents.
# Integrate in (M, Phi, PhiBar, mu, T) separately for each flavor. Only the
# five local variables couple inside the integral. Apply dM/dphi and the seed
# directions *after* integrating, so neither 5x5 nor 8x8 duals enter the loop.
const _PNJLFirstOrder = Union{Float64,ForwardDiff.Dual{<:Any,Float64}}

@inline function _use_pnjl_moments(model, x, mu, T, xi, kw)
    return model isa PNJLModel && xi isa Union{Float64,Integer} &&
        T isa _PNJLFirstOrder && ForwardDiff.value(T) > 0 &&
        eltype(x) <: _PNJLFirstOrder && eltype(mu) <: _PNJLFirstOrder &&
        promote_type(eltype(x),eltype(mu),typeof(T)) <: _PNJLFirstOrder &&
        get(kw, :thermo_quadrature_policy, _default_finite_policy(model)) in (:tensor_gauss, :rs_finite_c2)
end

# L = log(1 + 3 Phi z + 3 PhiBar z^2 + z^3), t=log(z).
# Return L_t, L_Phi, L_PhiBar, L_tt and optionally L. For t>0
# factor out z^3 before applying the same polynomial floor as calculate_log_sum.
@inline function _loop_derivatives(t, z, a, b, ::Val{Full}) where Full
    inverted = t > 0
    c, d = inverted ? (b,a) : (a,b)
    f = 1 + z*(c + z*(d + z))
    floor = PNJLIntegrals.POLYAKOV_EPS
    r = f > floor ? z/f : 0.0
    n = r*(c + z*(2d + 3z))
    v = r*(c + z*(4d + 9z)) - n*n
    l = Full ? log(max(f,floor)) : 0.0
    return inverted ? (3-n,3r*z,3r,v,3t+l) : (n,3r,3r*z,v,l)
end

@inline function _thermal_moments(M, A, B, mu, T, xi, nodes, full::Val{Full},
                                   ::Val{Second}) where {Full,Second}
    p, c, w = nodes
    it = inv(T)
    # The smaller fugacity is a constant multiple of the larger one
    # outside the Fermi sea. This also covers negative chemical potentials.
    ratio = exp(-2abs(mu)*it)
    acc = zero(SVector{Second ? 21 : 6,Float64})
    @inbounds for i in eachindex(p,c,w)
        E = PNJLIntegrals._calculate_rs_distribution_energy(M,p[i],xi,c[i])
        a, b = (mu-E)*it, (-mu-E)*it
        z = exp(-abs(mu < 0 ? b : a))
        small = abs(mu) > E ? exp((-abs(mu)-E)*it) : ratio*z
        zq, za = mu < 0 ? (small,z) : (z,small)
        n, u, v, h, l = _loop_derivatives(a,zq,3A,3B,full)
        m, y, x, k, r = _loop_derivatives(b,za,3B,3A,full)
        d = M/E
        # P_th, then its gradient. Entropy is needed only in the full rule.
        s = Full ? l+r-a*n-b*m : 0.0
        g = SVector(T*(l+r), -d*(n+m), T*(u+x), T*(v+y), n-m, s)
        if Second
            # L_tPhi=(1-L_t)L_Phi, L_PhiPhiBar=-L_Phi L_PhiBar.
            nu, nv, mx, my = (1-n)*u, (2-n)*v, (2-m)*x, (1-m)*y
            H = SVector(
                d*d*it*(h+k) - (1-d*d)/E*(n+m),
                -d*(nu+mx), -d*(nv+my), -d*it*(h-k), d*it*(a*h+b*k),
                -T*(u*u+x*x), -T*(u*v+x*y), nu-mx, u+x-a*nu-b*mx,
                -T*(v*v+y*y), nv-my, v+y-a*nv-b*my,
                it*(h+k), it*(b*k-a*h), it*(a*a*h+b*b*k))
            acc += (2w[i])*vcat(g,H)
        else
            acc += (2w[i])*g
        end
    end
    return acc
end

@inline _lift_moments(y::SVector{5,Float64},a) = a

@inline function _lift_moments(y::SVector{5,<:ForwardDiff.Dual},a)
    primal = ForwardDiff.value.(y)
    g = SVector(a[2],a[3],a[4],a[5],a[6])
    H = @SMatrix [
        a[7]  a[8]  a[9]  a[10] a[11]
        a[8]  a[12] a[13] a[14] a[15]
        a[9]  a[13] a[16] a[17] a[18]
        a[10] a[14] a[17] a[19] a[20]
        a[11] a[15] a[18] a[20] a[21]
    ]
    dy = y - primal
    return vcat(SVector(a[1]+sum(g .* dy)), g+H*dy)
end

# The three Polyakov potentials and the regulated vacuum term are evaluated
# with their original formulas. Differentiating this small algebraic part
# outside the quadrature keeps their clamps and mass regularization identical.
@inline function _pnjl_local_pressure(model,y)
    phi = SVector(y[1],y[2],y[3])
    masses = calculate_mass_vec(model,phi)
    return -(calculate_chiral(model,phi) + polyakov_potential(model,y[4],y[5],y[6]) +
        vacuum_contribution(model,masses))
end

function _pnjl_moments(model::PNJLModel,x,mu,T,xi,p_num,t_num,full::Val{Full},kw,trial=nothing) where Full
    PNJLIntegrals.validate_rs_anisotropy(xi)
    isfinite(ForwardDiff.value(T)) || throw(ArgumentError("T_fm must be finite"))
    PNJLIntegrals.validate_thermal_quadrature_controls(
        get(kw,:thermo_quadrature_rtol,1e-8),get(kw,:thermo_quadrature_atol,1e-10),
        get(kw,:thermo_quadrature_maxevals,10^7))
    nodes = isnothing(trial) ?
        PNJLIntegrals.finite_thermal_nodes(get(kw, :thermo_quadrature_policy, _default_finite_policy(model)),
            p_num, iszero(xi) && t_num > 0 ? 1 : t_num, xi, model.params.thermal_p_max_inv_fm) : trial
    phi = SVector(x[1],x[2],x[3])
    masses = calculate_mass_vec(model,phi)
    y = SVector(phi...,x[4],x[5],T)
    cold = ForwardDiff.gradient(z -> _pnjl_local_pressure(model,z),y)
    # Isospin symmetry often gives equal primal integrands. The tangent
    # directions are still different, so lift each flavor independently.
    args(i) = SVector(masses[i],x[4],x[5],mu[i],T)
    u,d,s = args(1),args(2),args(3)
    thermal(z) = _thermal_moments(ForwardDiff.value.(z)...,xi,nodes,full,
        Val(eltype(z) <: ForwardDiff.Dual))
    au = thermal(u)
    ad = isequal(ForwardDiff.value(u[1]),ForwardDiff.value(d[1])) &&
         isequal(ForwardDiff.value(u[4]),ForwardDiff.value(d[4])) ? au : thermal(d)
    a,b,c = _lift_moments(u,au),_lift_moments(d,ad),_lift_moments(s,thermal(s))
    G,K = -4model.params.G_fm2,2model.params.K_fm5
    gap = SVector(
        cold[1]+G*a[2]+K*(phi[3]*b[2]+phi[2]*c[2]),
        cold[2]+G*b[2]+K*(phi[3]*a[2]+phi[1]*c[2]),
        cold[3]+G*c[2]+K*(phi[2]*a[2]+phi[1]*b[2]),
        cold[4]+a[3]+b[3]+c[3], cold[5]+a[4]+b[4]+c[4])
    rho = SVector(a[5],b[5],c[5])
    pressure = Full ? _pnjl_local_pressure(model,y)+a[1]+b[1]+c[1] : nothing
    entropy = Full ? cold[6]+a[6]+b[6]+c[6] : nothing
    return (; gap,rho,pressure,entropy,masses)
end

# Compress the *discrete* finite-cutoff RS measure for trial steps only.
# u = p*sqrt(1+xi*c^2). Lanczos on the diagonal matrix of u values with
# initial vector sqrt(w/sum(w)) gives the Gauss rule for this measure.
# It retains the angle-dependent endpoint, unlike an infinite-domain rescaling.
const _TrialRule = NTuple{3,Vector{Float64}}
const _trial_cache = Dict{Tuple{Int,Int,Float64,Float64},_TrialRule}()
const _trial_lock = ReentrantLock()

function _radial_trial_rule(p_num,t_num,cutoff,xi)
    p,c,w = _pnjl_model_cached_nodes(p_num,t_num;p_max_inv_fm=cutoff)
    u = vec(p .* sqrt.(1 .+ xi .* c.^2))
    total = sum(w)
    v = vec(sqrt.(w ./ total))
    prev = zeros(length(v))
    diag,off = zeros(p_num),zeros(p_num-1)
    for i in 1:p_num
        beta = i == 1 ? 0. : off[i-1]
        @. prev = u*v-beta*prev
        diag[i] = dot(v,prev)
        i == p_num && break
        @. prev -= diag[i]*v
        off[i] = norm(prev)
        @. prev /= off[i]
        prev,v = v,prev
    end
    rule = eigen(SymTridiagonal(diag,off))
    return rule.values,zeros(p_num),total .* rule.vectors[1,:].^2
end

function _trial_rule(model,T,xi,p_num,t_num,policy)
    # C2 already uses the same small rule throughout each eligible solve.
    PNJLIntegrals.use_finite_rs(policy, p_num, t_num, xi) && return nothing
    model isa PNJLModel && policy in (:tensor_gauss, :rs_finite_c2) && T isa Float64 &&
        xi isa Float64 && 0 < abs(xi) <= 0.6 && 64 <= p_num <= 128 && t_num >= 8 ||
        return nothing
    cutoff = model.params.thermal_p_max_inv_fm
    T >= max(0.35,cutoff/64) || return nothing
    key = (p_num,t_num,cutoff,xi)
    return lock(_trial_lock) do
        get!(_trial_cache,key) do
            length(_trial_cache) >= 16 && delete!(_trial_cache,first(keys(_trial_cache)))
            _radial_trial_rule(key...)
        end
    end
end

# Always recompute near a root on the requested finite grid. Acceptance,
# thermodynamics and implicit derivatives also use that grid, independently.
@inline _requires_tensor(F) = maximum(x -> abs(ForwardDiff.value(x)), F) < 1e-6
